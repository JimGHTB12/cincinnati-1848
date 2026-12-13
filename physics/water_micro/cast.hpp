#pragma once
// Optional replacement for cast.hpp in a separately frozen rethrow.
// Keep its generated impacts.inl beside this file and use the original
// cast_host.inl. No second emitter or additional scene parameters.
#include "splash.hpp"
#define WM26_STRAND_SUBDIVISIONS 1
namespace wm26 {
struct Crossing {int node;float delay;float3 p,v,tangent;};
struct Flight26 {int key;float emerged,submerged;};
#ifdef WM26_CAST_EVENTS
#include WM26_CAST_EVENTS
#else
#include "impacts.inl"
#endif
struct Parcel {
    float station,delay;
    float3 p,v,tangent;
    float normalSpeed()const{
        // Only the component perpendicular to the wet fibres displaces
        // water. Remove tangential motion relative to the river current.
        auto slip=add3(v,{.56f,0,.02f});
        float down=-v.y+dot3s(slip,tangent)*tangent.y;
        return fmaxf(0,down);
    }
    float3 travel(int side,float dt,float angle,float lift,float across,float drag)const{
        auto along=norm({tangent.x,0,tangent.z});
        float3 out={side*along.z,0,-side*along.x};
        auto initial=add3(p,scaled(out,.92308f*ropeRadius));
        float speed=normalSpeed();
        auto lateral=add3(scaled(out,cosf(angle)),scaled(along,sinf(angle)));
        auto motion=add3(scaled(lateral,speed*across),{.18f*v.x,speed*lift,.18f*v.z});
        float span=-expm1f(-dt*drag)/drag;
        return add3(initial,{motion.x*span,motion.y*span+(span-dt)*gravity/drag,
                             motion.z*span+.59f*(dt-span)});
    }
};
inline Parcel interpolate(const Crossing& a,const Crossing& b,float f){
    return {lerp1(a.node,b.node,f),lerp1(a.delay,b.delay,f),blend3(a.p,b.p,f),
            blend3(a.v,b.v,f),norm(blend3(a.tangent,b.tangent,f))};
}
// Clip the material arc in arrival time. Never connect a dry gap between
// two wet bights. Only the last fractional segment changes length at a front.
template<class F> inline void wetArcs(const Crossing* points,unsigned count,float age,F visit){
    std::vector<Parcel> arc;
    auto flush=[&](){if(arc.size()>=2)visit(arc);arc.clear();};
    for(unsigned i=1;i<count;++i){
        auto& a=points[i-1];auto& b=points[i];
        if(b.node!=a.node+1||fminf(a.delay,b.delay)>=age){flush();continue;}
        float left=0,right=1;
        if(a.delay>=age)left=clip((age-a.delay)/(b.delay-a.delay));
        if(b.delay>=age)right=clip((age-a.delay)/(b.delay-a.delay));
        if(right-left<.0001f){flush();continue;}
        if(arc.empty())arc.push_back(interpolate(a,b,left));
        arc.push_back(interpolate(a,b,right));
        if(right<1)flush();
    }
    flush();
}
inline float fraction(float station){
    float first=entries[0].node,final=entries[std::size(entries)-1].node;
    return clip((station-first)/fmaxf(1,final-first));
}
template<class Mesh> inline void frontSheet(Mesh& m,const std::vector<Parcel>& arc,float age,int side){
    constexpr unsigned R=14,S=6;
    unsigned base=m.p.size(),seed=side>0?713:269;
    for(const auto& e:arc){
        float u=fraction(e.station);
        float now=fmaxf(0,age-e.delay);
        float fold=grain(4.2f*u,2,seed),ruffle=grain(12.6f*u,1,seed+1);
        float swell=grain(2.1f*u,3,seed+2);
        float end=ramp(0,.21f,u)*ramp(1,.76f,u);
        float thrust=(.066f+.044f*swell+.042f*fold+.018f*ruffle)*(.29f+.71f*end);
        float span=.022f+.019f*fold+.009f*ruffle;
        for(unsigned j=0;j<=R;++j){
            float v=float(j)/R;
            float dt=fmaxf(0,now-(1-v)*span);
            float bead=grain(20.f*u+fold,2*v,seed+7)-.5f;
            float lateral=.071f+.028f*swell+.041f*v+.041f*v*v+.005f*bead;
            float sweep=.29f*(fold-.5f)+.17f*(ruffle-.5f)+.18f*(2*u-1);
            auto p=e.travel(side,dt,sweep,thrust*(.27f+.73f*v+.06f*bead),lateral,3.75f+1.4f*v);
            p.y-=.014f*sqr(1-v)+.003f*(1-ramp(0,.007f,dt));
            p.y+=.0048f*bead*v*ramp(0,.028f,dt);
            m.p.push_back(p);m.n.push_back({});
        }
    }
    for(unsigned i=1;i<arc.size();++i)for(unsigned j=0;j<R;++j){
        unsigned a=base+(i-1)*(R+1)+j,b=a+R+1;
        float u=fraction(.5f*(arc[i-1].station+arc[i].station)),v=(j+.5f)/R;
        float now=age-.5f*(arc[i-1].delay+arc[i].delay);
        float hole=grain(u*14,v*3.2f,seed+9),lace=grain(u*29,v*5.9f,seed+10);
        float stretch=ramp(.046f,.185f,now)*(.26f+.74f*v);
        if(hole+.21f*lace>1.153f-.43f*stretch)continue;
        for(auto f:{uint3{a,b,a+1},uint3{a+1,b,b+1}}){
            if(fmaxf(m.p[f.x].y,fmaxf(m.p[f.y].y,m.p[f.z].y))<-.017f)continue;
            auto n=cross3s(sub3(m.p[f.y],m.p[f.x]),sub3(m.p[f.z],m.p[f.x]));
            if(dot3s(n,n)<1e-21f)continue;
            Splash::face(m,f.x,f.y,f.z,SHEET);
            m.n[f.x]=add3(m.n[f.x],n);
            m.n[f.y]=add3(m.n[f.y],n);
            m.n[f.z]=add3(m.n[f.z],n);
        }
    }
    for(unsigned i=base;i<m.n.size();++i){
        float d=dot3s(m.n[i],m.n[i]);
        m.n[i]=d>1.e-30f?scaled(m.n[i],1.f/sqrtf(d)):float3{0,1,0};
    }
    unsigned start=m.p.size();
    float3 prev={0,1,0};
    auto top=[&](unsigned j){return m.p[base+j*(R+1)+R];};
    for(unsigned i=0;i<arc.size();++i){
        auto p=top(i);float u=fraction(arc[i].station);
        auto tangent=norm(sub3(top(i+1<arc.size()?i+1:i),top(i?i-1:0)));
        if(dot3s(tangent,tangent)<.9f)tangent=arc[i].tangent;
        auto axis=cross3s(tangent,prev);
        if(dot3s(axis,axis)<1.e-8f)axis=cross3s(tangent,fabsf(tangent.z)<.95f?float3{0,0,1}:float3{0,1,0});
        auto ex=norm(axis),ey=norm(cross3s(ex,tangent));prev=ey;
        float now=age-arc[i].delay;
        float rho=.00077f+.00114f*sqr(grain(36*u,1,seed+19));
        float radius=rho*ramp(0,.003f,now)*ramp(-.012f,.003f,p.y)*ramp(.261f,.125f,now);
        for(unsigned j=0;j<S;++j){
            float a=tau*j/S;
            auto n=add3(scaled(ex,cosf(a)),scaled(ey,sinf(a)));
            m.p.push_back(add3(p,scaled(n,radius)));m.n.push_back(n);
        }
        if(i&&top(i-1).y>-.012f&&p.y>-.012f)
            for(unsigned j=0;j<S;++j){
                unsigned a=start+(i-1)*S+j,b=start+(i-1)*S+(j+1)%S;
                Splash::face(m,a,a+S,b,SHEET);Splash::face(m,b,a+S,b+S,SHEET);
            }
    }
}
struct CastDrop {
    int key,side;
    Parcel origin;
    float radius,release,angle,lift,across;
    float3 position(float t)const{
        return origin.travel(side,t,angle,lift,across,.0018f/radius);
    }
    float3 axis(float t)const{
        return norm(sub3(position(t+.0007f),position(t)));
    }
    float verticalSpeed(float t)const{
        float drag=.0018f/radius;
        return origin.normalSpeed()*lift*expf(-t*drag)+gravity*expm1f(-t*drag)/drag;
    }
    float aspect(float t)const{return 1+.64f*expf(-t*13);}
    float halfHeight(float t)const{
        float a=aspect(t),c=sqr(axis(t).y);
        return radius*sqrtf(c*a*a+(1-c)/a);
    }
};
template<class Visit> inline unsigned castDrops(Visit visit){
    // Quasi-uniform release sites in material coordinates. Each one uses
    // its own arrival time, velocity, tangent and exact water contact point.
    constexpr int droplets=24;
    unsigned count=0;
    for(unsigned j=1;j<std::size(entries);++j){
        auto& a=entries[j-1];auto& b=entries[j];
        if(b.node!=a.node+1)continue;
        int start=a.node*droplets/divisions,finish=b.node*droplets/divisions;
        for(int i=start;i<finish;++i)for(int side:{-1,1}){
            int key=i*19+side;
            float f=(i-start+hash(key,0,25))/(finish-start);
            auto e=interpolate(a,b,f);
            if(e.normalSpeed()<.2f)continue;
            float radius=.00063f+.00248f*sqr(hash(key,0,42));
            // A detached bead cannot form at t=0. Use a lower bound
            // proportional to the capillary-inertial time sqrt(rho r^3/gamma).
            float pinch=.55f*sqrtf(radius*radius*radius/tensionDensity);
            float release=e.delay+fmaxf(pinch,.031f*sqr(hash(key,0,67)));
            visit(count++,CastDrop{key,side,e,radius,release,1.65f*(hash(key,0,48)-.5f),
                      .075f+.29f*sqr(hash(key,0,99)),.067f+.196f*hash(key,0,83)});
        }
    }
    return count;
}
template<class Mesh> void cast(double time,Mesh& mesh){
    float age=float(time-firstContact);
    if(age<=0||age>.94f)return;
    if(age<=.4f)wetArcs(entries,std::size(entries),age,[&](const std::vector<Parcel>& arc){
        for(int side:{-1,1})frontSheet(mesh,arc,age,side);
    });
    castDrops([&](unsigned index,const CastDrop& drop){
        float dt=age-drop.release;
        if(dt<=0)return;
#ifdef WM26_FLIGHT_TABLE
        if(index>=std::size(flights26)||flights26[index].key!=drop.key)
            throw std::runtime_error("unpaired spray and water return");
        auto flight=flights26[index];
        if(dt<flight.emerged||dt>=flight.submerged)return;
#else
        (void)index;
        if(drop.position(dt).y<drop.origin.p.y-.0003f)return;
#endif
        Splash::bead(mesh,drop.position(dt),drop.radius,drop.axis(dt),drop.aspect(dt),DROP);
    });
}
} // wm26
