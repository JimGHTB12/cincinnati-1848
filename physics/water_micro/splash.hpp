#pragma once
#include "hydro_cache.hpp"
// CPU tessellation of a finite splash, using the same Y-up SI world as #03.
// Output requires p, n, tri and mat vectors (CUDA float3,uint3,uchar4).
namespace wm26 {
enum Phase {SHEET=0,DROP=1,BUBBLE=2};
struct Splash {
    Track track;
    Cache cache;
    Splash(std::string river,std::string path):track(river){cache.load(path);}
    struct Birth {float3 p,velocity;float vy,across;};
    Birth birth(int part,double t,float u,float impulse,float transverse)const{
        Impact e=contacts[part];
        auto p=origin(track,e,t,u);
        auto pose=track.pose(t);
        p.y=cache.sample(part,t,u,0);
        // Match pre-wake probe velocity, no feedback of the self wake.
        float rise=std::max(0.f,track.approach(double(e.frame)/24.,e.port));
        float rel=dot3s(pose.b,{-1.1666667f+.62f,0,-.16666667f+.029f});
        float speed=e.scale*sqrtf(rel*rel+sqr(3.2f*rise));
        float across=transverse*speed;
        float vy=impulse*speed;
        auto vel=add3({-1.1666667f,vy,-.16666667f},pose.rotate({-.43f*rel,across*e.sign,0}));
        return {p,vel,vy,across};
    }
    static float3 ballistic(const Birth& b,float age){
        float3 p=add3(b.p,scaled(b.velocity,age));
        p.y-=.5f*gravity*age*age;
        return p;
    }
    template<class Mesh> static void face(Mesh& m,unsigned a,unsigned b,unsigned c,Phase ph){
        auto n=cross3s(sub3(m.p[b],m.p[a]),sub3(m.p[c],m.p[a]));
        if(dot3s(n,n)<1.e-21f)return;
        m.tri.push_back({a,b,c});
        // Proof uses k32 + distinct RGB sentinels. Production checks this
        // only on the dedicated spray instance. No kind-table extensions.
        m.mat.push_back({68,(unsigned char)(53+int(ph)),37,32});
    }
    template<class Mesh> static void bead(Mesh& m,float3 p,float r,float3 axis,float aspect,Phase phase){
        if(r<.00018f)return;
        constexpr unsigned S=8;
        unsigned base=m.p.size();
        float3 tangent=fabsf(axis.z)<.96f?float3{0,0,1}:float3{0,1,0};
        float3 ex=norm(cross3s(axis,tangent)),ez=cross3s(axis,ex);
        float a=1.f/sqrtf(aspect);
        for(unsigned j=0;j<5;++j){
            float angle=j*tau/8;
            for(unsigned k=0;k<(j==0||j==4?1:S);++k){
                auto n=add3(scaled(ex,cosf(k*tau/S)),scaled(ez,sinf(k*tau/S)));
                n=scaled(n,sinf(angle));
                float y=cosf(angle);
                m.p.push_back(add3(p,add3(scaled(n,r*a),scaled(axis,r*y*aspect))));
                m.n.push_back(norm(add3(scaled(n,1/a),scaled(axis,y/aspect))));
            }
        }
        for(unsigned k=0;k<S;++k){
            unsigned a0=base+1+k,a1=base+1+(k+1)%S;
            face(m,base,a0,a1,phase);
            for(int j=0;j<2;++j){
                face(m,a0,a0+S,a1,phase);face(m,a1,a0+S,a1+S,phase);
                a0+=S;a1+=S;
            }
            face(m,a1,a0,base+1+3*S,phase);
        }
    }
    // Use the actual tessellation and diagonal of the yawl's lapstrake.
    // s and v are local barycentric coordinates on each pair of triangles.
    // A rivulet tracks the moving log down to its projecting lower edge.
    static float3 plank(int k,int j,int sign,float s,float v){
        auto corner=[&](int col,int row,float lip){
            float a=-2.71+col*5.42/96;
            float q=a/2.71f,h=row/9.f,q4=sqr(sqr(q));
            float x=a-.18f*(1-h)*q4*q;
            float width=(.881f-.85f*powf(q,2.2f))*(.55f+.45f*sqrtf(h));
            return float3{x,sign*(width+lip),-.25f+.744f*h+.078f*q*q+.21f*q4};
        };
        auto a=corner(k,j,.021f),c=corner(k+1,j+1,0);
        auto side=s>v?corner(k+1,j,.021f):corner(k,j+1,0);
        return add3(add3(scaled(a,1-fmaxf(s,v)),scaled(side,fabsf(v-s))),scaled(c,fminf(s,v)));
    }
    template<class Mesh> void trails(double t,int part,float age,Mesh& m)const{
        if(age<=.069f||age>.746f||part==2)return;
        auto pose=track.pose(t);int sign=contacts[part].sign;
        for(int i=0;i<37;++i){
            int key=part*103+i;
            float u=.17f+.667f*hash(key,673);
            float f=focus(u);
            float s=(2.58f-.401f*u+2.71f)*(96.f/5.42f);
            int k=int(s);s-=k;
            float start=.077f+.052f*hash(key,769);
            float life=.314f+.288f*hash(key,13);
            float dt=age-start;
            if(dt<=0||dt>life)continue;
            float wet=.033f+.033f*grain(22*u,3,813)+.054f*f;
            wet*=.70f+.30f*hash(key,82);
            float h=9*(wet-plank(k,0,sign,s,0).z)/.744f;
            if(h<0)continue;
            int row=int(h);
            float speed=.039f+.172f*hash(key,837);
            float travel=speed*fmaxf(0.f,dt-.046f)*(1-expf(-dt*14.f));
            float v=fmaxf(.015f,h-row-travel*9/.744f);
            float lateral=.027f*sinf(13*dt+key)*ramp(0,.24f,dt);
            auto anchor=plank(k,row,sign,clip(s+lateral),v);
            float envelope=ramp(0,.032f,dt)*ramp(life,life-.117f,dt);
            float r=(.00057f+.00159f*sqr(hash(key,61)))*envelope;
            float locked=ramp(.091f,.015f,v);
            anchor.y+=sign*r*(.12f+.19f*locked);
            auto center=pose.world(anchor);
            if(center.y<cache.sample(part,t,u,0)-r)continue;
            bead(m,center,r,pose.u,1.09f+speed*2.65f+.36f*locked,DROP);
        }
    }
    template<class Mesh> void frame(double t,Mesh& m)const{
        if(t<409./24||t>=17.8)return;
        for(int part=0;part<3;++part){
            Impact e=contacts[part];
            float age=float(t-double(e.frame)/24.);
            trails(t,part,age,m);
            if(age<=0||age>.61f)continue;
            // A curved curtain of consecutive liquid parcels. Older parcels
            // form its rim. Newest points intersect the live surface.
            constexpr int rows=23,cols=167;
            unsigned base=m.p.size();
            if(age<.245f){
                for(int i=0;i<=cols;++i){
                    float u=float(i)/cols;
                    float crenel=grain(u*18,part+.4f,73);
                    float lip=grain(u*35,part*.77f,11);
                    float shape=sinf(.5f*tau*u)*(.58f+.26f*crenel+.28f*lip);
                    float root=.51f+.017f*(grain(12*u,1,14)-.5f);
                    float surge=expf(-sqr((u-root)/.104f))+.46f*expf(-sqr((u-.379f)/.044f));
                    float launch=.031f*u+.011f*crenel+.006f*lip;
                    float span=(.11f+.032f*crenel+.036f*focus(u))*e.scale;
                    for(int j=0;j<=rows;++j){
                        float v=float(j)/rows;
                        float dt=v*std::min(span,std::max(0.f,age-launch));
                        float phase=age-launch-dt;
                        float env=ramp(0,.024f,phase)*ramp(.135f,.047f,phase);
                        float fold=grain(27*u+lip,phase*38,319+part)-.5f;
                        float rise=.43f+.73f*shape+surge*(e.port?.17f:.78f+.41f*fold);
                        float across=(.43f+.36f*lip+.27f*fold+.21f*v*v)*(.72f+.28f*env);
                        auto b=birth(part,t-dt,u,rise*env,across);
                        auto p=ballistic(b,dt);
                        p.y-=.0048f*(1-v);
                        p.y+=.0095f*env*v*(grain(39*u,6*v+age*15,317)-.5f);
                        p.y-=.022f*ramp(.198f,.243f,age);
                        if(p.y<b.p.y-.018f)p.y=b.p.y-.018f;
                        m.p.push_back(p);m.n.push_back({});
                    }
                }
                for(int i=0;i<cols;++i)for(int j=0;j<rows;++j){
                    unsigned a=base+i*(rows+1)+j,b=a+rows+1;
                    float tear=grain(i*.127f,j*.196f,719+part);
                    if(tear>.98f-.36f*j/rows-.12f*ramp(.09f,.168f,age))continue;
                    for(auto f:{uint3{a,b,a+1},uint3{a+1,b,b+1}}){
                        auto n=cross3s(sub3(m.p[f.y],m.p[f.x]),sub3(m.p[f.z],m.p[f.x]));
                        face(m,f.x,f.y,f.z,SHEET);
                        m.n[f.x]=add3(m.n[f.x],n);
                        m.n[f.y]=add3(m.n[f.y],n);
                        m.n[f.z]=add3(m.n[f.z],n);
                    }
                }
                for(unsigned j=base;j<m.n.size();++j)m.n[j]=norm(m.n[j]);
            }
            for(int j=0;j<(e.port?26:139);++j){
                int k=part*500+j;
                float u=j<94?.06f+.88f*hash(k,391):.314f+.337f*hash(k,391);
                float dt=age-.031f*u-.081f*hash(k,84);
                if(dt<=0)continue;
                float power=.64f+1.19f*sqr(hash(k,47))+(e.port?.15f:.86f)*focus(u);
                auto b=birth(part,t-dt,u,power,.45f+.88f*hash(k,38));
                float r=(.00044f+.00153f*sqr(hash(k,32)))*(j<94?1.f:.7f);
                float flight=2*b.vy/gravity;
                if(dt<flight){
                    auto p=ballistic(b,dt);
                    auto axis=b.velocity;axis.y-=gravity*dt;
                    bead(m,p,r,norm(axis),1.07f+.26f*hash(k,91),DROP);
                }else{
                    float wetAge=dt-flight;
                    float life=.101f+.29f*hash(k,3864);
                    if(wetAge>=life||hash(k,3)<.29f)continue;
                    auto p=add3(ballistic(b,flight),scaled({-.62f,0,-.029f},wetAge));
                    auto pose=track.pose(t);
                    float x=dot3s(sub3(p,pose.c),pose.b);
                    // Reconstruct the arc coordinate of the drifting drop.
                    float a=e.port?(.43f-x)/.39f:(2.58f-x-.117f)/.34f;
                    a=clip(a);
                    auto rim=origin(track,e,t,a);
                    float offset=dot3s(sub3(p,rim),pose.p)*e.sign;
                    if(offset<0)continue;
                    p.y=cache.sample(part,t,a,offset)-r*.18f;
                    bead(m,p,1.55f*r*ramp(life,.78f*life,wetAge),{0,1,0},.73f,BUBBLE);
                }
            }
        }
    }
};
}
