#pragma once
#ifndef SC40_EXISTING_WM26
#include "../water_micro/splash.hpp"
#endif
#include "field.h"
namespace sc40 {
using namespace wm26;
inline void emit(State& state,Ring r){
    if(state.count>=512)throw std::runtime_error("impact capacity");
    state.rings[state.count++]=r;
}
template<class Mesh> void grid(Mesh& m,unsigned first,int cols,int rows){
    auto tri=[&](unsigned a,unsigned b,unsigned c){
        auto N=cross3s(sub3(m.p[b],m.p[a]),sub3(m.p[c],m.p[a]));
        if(dot3s(N,N)<1e-21f)return;
        for(auto i:{a,b,c})m.n[i]=add3(m.n[i],N);
        Splash::face(m,a,b,c,SHEET);
    };
    for(int i=0;i<cols;i++)for(int j=0;j<rows;j++){
        unsigned a=first+i*(rows+1)+j,b=a+rows+1;
        tri(a,b,b+1);tri(a,b+1,a+1);
    }
    for(size_t j=first;j<m.n.size();j++)m.n[j]=norm(m.n[j]);
}
struct Curtain:Splash {
    using Splash::Splash;
    // Label parcels by arc and emission time. No vertex changes phase on
    // a frame boundary. The last parcels fall naturally below the river.
    float delay(int part,float u)const{
        return .026f*u+.009f*grain(17*u,part,13)+.006f*grain(43*u,part,17);
    }
    Birth parcel(int part,float u,float phase)const{
        auto e=contacts[part];
        float serration=grain(u*31,part,63),lobe=grain(u*12,part,71);
        float peak=expf(-sqr((u-.52f)/.104f))+.54f*expf(-sqr((u-.365f)/.042f));
        float envelope=ramp(.145f+.058f*lobe,.011f,phase);
        float fold=grain(22*u,phase*25,75+part)-.5f;
        float lift=(.38f+.78f*sinf(3.141593f*u)+.82f*peak)*
                   (.63f+.28f*lobe+.34f*serration+.32f*fold)*envelope;
        double when=e.frame/24.+delay(part,u)+phase;
        auto b=birth(part,when,u,lift,.32f+.31f*serration+.16f*fold+.22f*envelope);
        b.p.y-=.0028f;
        return b;
    }
    float level(int part,double t,float3 p)const{
        auto e=contacts[part];auto pose=track.pose(t);
        float x=dot3s(sub3(p,pose.c),pose.b);
        float u=clip(e.port?(.43f-x)/.39f:(2.58f-x-.117f)/.34f);
        auto rim=origin(track,e,t,u);
        return cache.sample(part,t,u,e.sign*dot3s(sub3(p,rim),pose.p));
    }
    struct Drop {Birth b;double time;float flight,radius,neck,kick;int part;};
    std::vector<Drop> drops;
    void initialize(){
        for(int part=0;part<3;part++)for(int strand=0;strand<3;strand++){
            float u=.01f;int i=0;
            while(u<.99f){
                int k=part*12000+strand*3000+i++;
                float a=.000135f+.000922f*sqr(wm26::hash(k,92)); // ligament radius
                float lambda=9.02f*a; // fastest RP mode
                float r=cbrtf(.75f*a*a*lambda);
                float neck=2.92f*sqrtf(a*a*a/tensionDensity);
                float phase=.001f+.035f*strand+.014f*wm26::hash(k,74);
                auto b=parcel(part,u,phase);
                // Small capillary recoil following ligament contraction.
                float kick=sqrtf(tensionDensity/a)*(.12f+.43f*wm26::hash(k,53));
                b.velocity.y+=kick;b.vy+=kick;
                auto e=contacts[part];
                double start=e.frame/24.+delay(part,u)+phase;
                float lo=b.vy/gravity,hi=2*lo+.13f;
                auto above=[&](float dt){auto p=ballistic(b,dt);return p.y>level(part,start+dt,p);};
                if(above(lo)&&!above(hi)){
                    for(int j=0;j<17;j++){
                        float mid=(lo+hi)*.5f;
                        if(above(mid))lo=mid;else hi=mid;
                    }
                    drops.push_back({b,start,hi,r,neck,kick,part});
                }
                u+=lambda/(e.port?.39f:.44f);
            }
        }
    }
    template<class Mesh> void ligament(Mesh& m,const Drop& d,float a,float3 p)const{
        // The fastest inviscid growth time is 1/0.343 times the capillary
        // time. After three e-foldings the neck contracts to zero. The
        // attached endpoint follows the unrecoiled sheet parcel.
        float phase=a/(3*d.neck);
        if(phase>=1||a*d.kick<.00008f)return;
        float base=d.radius*.529f*ramp(0,.15f,phase);
        unsigned first=m.p.size();
        for(int i=0;i<=8;i++){
            float angle=wm26::tau*i/8;
            for(int j=0;j<=6;j++){
                float u=j/6.f;
                float r=base*(1-ramp(.12f,1,phase))*(1+.43f*cosf(wm26::tau*u));
                m.p.push_back({p.x+r*cosf(angle),p.y-a*d.kick*u,p.z+r*sinf(angle)});
                m.n.push_back({});
            }
        }
        grid(m,first,8,6);
    }
    template<class Mesh> void frame(double t,Mesh& m,State& state){
        if(t<409./24||t>18.15)return;
        if(drops.empty())initialize();
        for(int part=0;part<3;part++){
            float age=float(t-contacts[part].frame/24.);
            if(age<=0)continue;
            trails(t,part,age,m);
            if(age>.65f)continue;
            constexpr int cols=192,rows=32;
            unsigned first=m.p.size();
            for(int i=0;i<=cols;i++){
                float u=float(i)/cols,dt=fmaxf(0,age-delay(part,u));
                for(int j=0;j<=rows;j++){
                    float phase=fminf(dt,.21f)*float(j)/rows;
                    auto b=parcel(part,u,phase);
                    float a=dt-phase;
                    auto p=ballistic(b,a);
                    // Taylor-Culick edge recession through a thinning film.
                    float thick=.00038f+.00053f*grain(19*u,part,32);
                    float retract=sqrtf(2*tensionDensity/thick)*fmaxf(0,a-.091f);
                    p.y-=retract*ramp(.11f,.01f,phase)*(.38f+.62f*grain(45*u,part,12));
                    p.y=fmaxf(b.p.y-.045f,p.y);
                    m.p.push_back(p);m.n.push_back({});
                }
            }
            grid(m,first,cols,rows);
        }
        for(const auto& d:drops){
            float a=float(t-d.time),wet=a-d.flight;
            if(a<=0||wet>.42f)continue;
            if(wet<.012f){
                auto p=ballistic(d.b,a);
                float3 axis=d.b.velocity;axis.y-=gravity*a;
                float stretch=1+1.46f*expf(-a/(d.neck+.001f))+.11f*expf(-a*26)*sinf(a/d.neck);
                ligament(m,d,a,p);
                bead(m,p,d.radius*ramp(0,2*d.neck,a),norm(axis),stretch,DROP);
            }
            if(wet>0&&d.radius>.00071f){
                auto p=ballistic(d.b,d.flight);
                emit(state,{p.x,p.z,wet,d.radius,d.radius*.31f,.32f,-.62f,-.029f});
            }
        }
    }
};
}
