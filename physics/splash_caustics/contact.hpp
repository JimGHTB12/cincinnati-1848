#pragma once
#include "splash.hpp"
namespace sc40 {
struct Entry { double time;float x,y,z,speed,radius,depth;int type; };
constexpr Entry events[]={
#include "events.inl"
};
struct Tread {float x,y,z,span,speed;};
constexpr Tread tread[2][541]={
#include "tread.inl"
};
inline Tread rim(int index,double t){
    double q=std::clamp((t-41.5)*120.,0.,540.);
    int i=std::min(539,int(q));float u=float(q-i);
    auto a=tread[index][i],b=tread[index][i+1];
    return {lerp1(a.x,b.x,u),a.y,a.z,lerp1(a.span,b.span,u),lerp1(a.speed,b.speed,u)};
}
template<class Mesh> void fans(double t,Mesh& m){
    if(t<41.5||t>46)return;
    // Continuous swept sheet. A width label traces a streamline from the
    // tire edge. Neighboring rows were shed at different positions and
    // times, avoiding a new disconnected hoop for every wheel sample.
    for(int axle=0;axle<2;axle++)for(int side:{-1,1}){
        constexpr int rows=38,cols=20;
        unsigned first=m.p.size();bool active=false;
        for(int i=0;i<=cols;i++){
            float u=float(i)/cols;
            for(int j=0;j<=rows;j++){
                float dt=.18f*j/rows;
                auto w=rim(axle,t-dt);
                active|=w.speed>.02f;
                float phase=grain(14*u,64*w.x,831+side);
                float speed=w.speed*(.54f+.48f*u+.38f*phase);
                float vy=speed*(.38f+.83f*sinf(3.14159265f*u));
                float h=dt*(vy-.5f*gravity*dt);
                float dz=.029f+dt*speed*(.64f+.54f*phase);
                m.p.push_back({w.x+u*w.span+.34f*speed*dt,w.y-.0013f+h,w.z+side*dz});
                m.n.push_back({});
            }
        }
        if(!active){m.p.resize(first);m.n.resize(first);continue;}
        grid(m,first,cols,rows);
        int key=int(floor(t*240));
        for(int i=key-48;i<=key;i++){
            float a=float(t-i/240.);auto w=rim(axle,i/240.);
            if(w.speed<.08f)continue;
            float u=wm26::hash(i,24+side),vy=w.speed*(.66f+1.24f*wm26::hash(i,147+side));
            float h=a*(vy-.5f*gravity*a);
            if(h<-.002f)continue;
            float3 v={.34f*w.speed,vy-gravity*a,side*w.speed*(.54f+.79f*u)};
            float3 p={w.x+u*w.span+v.x*a,w.y+h,w.z+side*.029f+v.z*a};
            Splash::bead(m,p,(.00032f+.00098f*wm26::hash(i,33))*ramp(0,.012f,a),
                         norm(v),1.19f,DROP);
        }
    }
}
struct Station {double time;float x,y,z,speed;};
constexpr Station perimeter[]={
#include "hoof.inl"
};
inline Station hoof(float u){
    float q=u*12;int i=int(q);float v=q-i;
    auto a=perimeter[i%12],b=perimeter[(i+1)%12];
    return {a.time+v*(b.time-a.time),lerp1(a.x,b.x,v),lerp1(a.y,b.y,v),
            lerp1(a.z,b.z,v),lerp1(a.speed,b.speed,v)};
}
template<class Mesh> void contactsAt(double t,Mesh& m,State& state){
    using namespace wm26;
    fans(t,m);
    for(auto e:events){
        float age=float(t-e.time);
        if(age<=0||age>=1.65f)continue;
        bool wheel=e.type==2,river=e.type==0;
        float amp=fminf(.19f*e.depth,sqr(e.speed)/(2*gravity))*(wheel?.19f:.36f);
        emit(state,{e.x,e.z,age,e.radius,amp,e.depth,river?-.17f:0,river?-.015f:0});
        if(wheel||age>.72f)continue;
        {
            constexpr int cols=96,rows=12;
            unsigned first=m.p.size();
            std::vector<float4> beads;
            for(int i=0;i<=cols;i++){
                float u=float(i)/cols;
                float angle=wm26::tau*u;
                float X=cosf(angle),Z=sinf(angle);
                Station p=river?hoof(u):Station{e.time,e.x+X*e.radius,e.y,e.z+Z*e.radius,e.speed};
                float a=fmaxf(0,float(t-p.time));
                if(river){
                    float r=hypotf(p.x-e.x,p.z-e.z);
                    X=(p.x-e.x)/r;Z=(p.z-e.z)/r;
                }
                float fold=grain(5*X,5*Z,173)+.55f*grain(14*X,14*Z,97);
                float lift=p.speed*(.58f+.86f*fold);
                float speed=(.32f+.26f*fold)*p.speed;
                if(age<=.33f)for(int j=0;j<=rows;j++){
                    float dt=a-fminf(a,.091f)*float(j)/rows;
                    float w=lift*expf(-(a-dt)*17);
                    float y=p.y-.0015f+dt*(w-.5f*gravity*dt);
                    m.p.push_back({p.x+X*speed*dt,y,p.z+Z*speed*dt});m.n.push_back({});
                }
                if(i%2==0&&i<cols&&a>.009f){
                    float dt=a-.009f;
                    float y=p.y+dt*(lift*1.17f-.5f*gravity*dt);
                    float r=.00046f+.00088f*wm26::hash(i,42);
                    if(y>p.y-.002f)beads.push_back({p.x+X*speed*dt,y,p.z+Z*speed*dt,
                        r*ramp(0,.022f,dt)});
                    float flight=2*lift*1.17f/gravity;
                    if(dt>flight&&dt<flight+.42f)
                        emit(state,{p.x+X*speed*flight,p.z+Z*speed*flight,dt-flight,
                                    r,r*.26f,e.depth,0,0});
                }
            }
            // Beads are appended separately below to preserve row indexing.
            if(age<=.33f)grid(m,first,cols,rows);
            for(auto b:beads)Splash::bead(m,{b.x,b.y,b.z},b.w,{0,1,0},1.16f,DROP);
        }
    }
}
}
