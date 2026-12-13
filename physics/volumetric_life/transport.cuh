#pragma once
// Include after the pinned module 7.6 atmosphere.cuh. No ownership of Scene.
#ifndef ATM_HAS_BASIN
#error "Include atmosphere_sim 7.6 atmosphere.cuh before transport.cuh"
#endif
namespace vl39 {
using namespace atm1848;
using atm1848::Scene;
static_assert(sizeof(Scene)==2128, "review module ABI");
#define VL __device__ __forceinline__
struct Majorants {const float* grid[maxRegions];};
struct RNG {
    unsigned state;
    VL float open(){
        state=state*747796405u+2891336453u;
        unsigned w=((state>>((state>>28)+4))^state)*277803737u;
        return (float(((w>>22)^w)>>9)+.5f)*0x1p-23f;
    }
    VL float flight(float rate){return -logf(open())/rate;}
};
enum Mode { March, Ratio, Delta };
VL float3 at(float3 p,float3 d,float t){return add(p,mul(d,t));}
// Mixtures of normalized lobes. Beam in this renderer stores E / pi.
VL float phase(float mu,float scale,bool ice=false){
    mu=fmaxf(-1.f,fminf(1.f,mu));
    if(ice)return .25f*(.58f*phase4(.76f*scale,mu)+.17f*phase4(-.32f*scale,mu)+.25f*phase4(.23f*scale,mu));
    return .25f*(.84f*phase4(.816f*scale,mu)+.125f*phase4(-.21f*scale,mu)+.035f*phase4(.958f*scale,mu));
}
// Preserve the integrated power from the four angular iterations in field.z.
// Redistribute the diffuse moment over successively wider lobes. The last
// represents the unresolved isotropic tail. No extra energy added to J.
VL float octaves(float u,float direct,bool ice){
    float a=.58f+.18f*(1.f-direct);
    float b=a*a,c=b*a;
    float g=(ice?.36f:.57f)*(.55f+.45f*direct);
    return (4.f*(phase(u,g,ice)+a*phase(u,g*.48f,ice)+b*phase(u,g*.22f,ice))+c)/(1.f+a+b+c);
}
VL float4 density(const Scene* s,int i,float3 q){
    const Region& r=s->r[i];
    float4 f=tex3D<float4>(r.density,q.x,q.y,q.z);
    if(f.x+f.y<=0.f || !s->motion[i][0])return f;
    // Two semi-Lagrangian displacement maps, with zero weight at reset.
    // Keep the original support mask. In the liquid core, also displace
    // the lookup by up to one cell using the same advected coordinate.
    // The paired reference bound must include a second halo of donors.
    float w=.5f-.5f*__cosf(9.42477796f*s->t);
    float n=0.f;float3 curl=v(0.f);
    #pragma unroll
    for(int j=0;j<2;++j){
        float3 dx=vector(tex3D<float4>(s->motion[i][j],q.x,q.y,q.z));
        float3 u=mul(sub(mul(q,r.h),dx),.365f);
        float a=j?1.f-w:w;
        float4 broad=turbulence(s,u),fine=turbulence(s,mul(u,2.87f));
        curl=add(curl,mul(add(mul(vector(broad),1.12f),mul(vector(fine),.21f)),a));
        n+=a*(.74f*broad.w+.26f*fine.w);
    }
    if(f.y>1.e-6f){
        // The modulation fades to zero at the edge of the optical support.
        // The unchanged coal field continues to use its original lighting.
        float blend=.91f*atm1848::sat(38.f*f.y)*atm1848::sat(f.y/(f.x+f.y));
        float3 x=add(q,make_float3(fminf(1.f,fmaxf(-1.f,curl.x)),
                                    fminf(1.f,fmaxf(-1.f,curl.y)),
                                    fminf(1.f,fmaxf(-1.f,curl.z))));
        float4 g=tex3D<float4>(r.density,x.x,x.y,x.z);
        float mass=(1.f-blend)*f.y+blend*g.y;
        float weight=blend*g.y/(mass+f.x);
        f.z+=weight*(g.z-f.z);
        f.w+=weight*(g.w-f.w);
        f.y=mass;
        n*=1.f+.53f*blend;
    }
    float amp=1.f+.8f*fminf(1.f,fmaxf(-1.f,n));
    f.x*=amp; f.y*=amp;
    return f;
}
VL float3 source(const Scene* s,float3 p,float3 rd,float4 f){
    float mu=dot3(rd,sun());
    float3 E=mul(beam(),cloudOnly(s,p)*regionalSun(s,p)*f.z);
    float3 ambient=make_float3(.14f,.17f,.20f);
    if(int(s->flags)&2){
        float2 uv=diffuseUv(rd,mu);
        ambient=mul(vector(tex2D<float4>(s->diffuse,uv.x,uv.y+.5f)),1.f/.946f);
    }
    float3 coal=rgb(make_float3(.263f,.224f,.2f),
        add(mul(E,.25f*phase4(.47f,mu)),mul(ambient,f.w)));
    // w for droplets includes module's three diffuse orders.
    float3 steam=mul(add(mul(E,phase(mu,1.f)),mul(make_float3(.557f,.615f,.698f),f.w)),.99f);
    return add(mul(coal,f.x),mul(steam,f.y));
}
VL float brickExit(float q,float d,int i){
    if(fabsf(d)<1.e-12f)return 1.e20f;
    return ((i+(d>0.f))*8.f-q)/d;
}
// Sweep common intervals. A region contributes only while inside its box.
// Competing extinction in coincident volumes is summed before compositing.
// Ratio/Delta require the per-frame majorants generated in bounds.cuh.
template<Mode mode,bool shadow>
__device__ inline float3 walk(const Scene* s,float3 eye,float3 rd,float len,float3 bg,
              float jitter,float3& trans,RNG& rng,const Majorants* bounds,float spacing=.50f){
    trans=v(1);
    if(!s || len<=0)return bg;
    unsigned mask=shadow?solarRegions(s,eye):rayRegions(s,eye,rd,len);
    float3 back=shadow||len>=1.e5f?bg:air(s,eye,rd,len,bg,&trans);
    if(!mask)return back;
    float3 dir=local(s,rd),inv=invdir(dir);
    float T=1.f,t=0.f;
    float3 L=v(0);
    while(mask && t<len && T>0.f){
        float end=len, step=1.e20f, rate=0.f;
        unsigned live=0;
        for(unsigned bits=mask;bits;bits&=bits-1){
            int i=__ffs(bits)-1;
            const Region& r=s->r[i];
            float3 o=local(s,sub(eye,r.origin));
            float farT;
            float nearT=interval(r,o,inv,farT);
            if(farT<=t || nearT>=len || farT<=nearT){mask&=~(1u<<i);continue;}
            if(nearT>t){end=fminf(end,nearT);continue;}
            end=fminf(end,farT);
            float3 q=mul(at(o,dir,t),1.f/r.h);
            // Bias only brick selection at a shared face, never a sample.
            float3 b=at(q,dir,.0005f);
            int x=min(r.nx/8-1,max(0,int(b.x/8)));
            int y=min(r.ny/8-1,max(0,int(b.y/8)));
            int z=min(r.nz/8-1,max(0,int(b.z/8)));
            float leave=fminf(brickExit(q.x,dir.x,x),fminf(brickExit(q.y,dir.y,y),brickExit(q.z,dir.z,z)));
            end=fminf(end,t+r.h*leave);
            if constexpr(mode==March){
                if(tex3D<float>(r.occupancy,x+.5f,y+.5f,z+.5f)==0.f)continue;
                step=fminf(step,r.h*spacing);
            }else{
                float m=bounds->grid[i][x+(r.nx/8)*(y+(r.ny/8)*z)];
                if(m<=0)continue;
                rate+=m;
            }
            live|=1u<<i;
        }
        if(end<=t){t=nextafterf(t,1.e20f);continue;}
        if(live){
            float cursor=t;
            while(cursor<end){
                float ds=fminf(step,end-cursor);
                float u;
                if constexpr(mode==March)u=cursor+ds*jitter;
                else {u=cursor+rng.flight(rate);if(u>=end)break;}
                float3 p=at(eye,rd,u),j=v(0);
                float k=0;
                for(unsigned bits=live;bits;bits&=bits-1){
                    int i=__ffs(bits)-1;
                    const Region& r=s->r[i];
                    float3 q=mul(local(s,sub(p,r.origin)),1.f/r.h);
                    float4 f=density(s,i,q);
                    k+=f.x+f.y;
                    if(!shadow && f.x+f.y>0)j=add(j,source(s,p,rd,f));
                }
                if(k>=0x1p-126f){ // Strict floating point reciprocal guard.
                    float a;
                    if constexpr(mode==March)a=-expm1f(-ds*k);
                    else {
                        if(k>rate){trans=v(__int_as_float(0x7fc00000));return trans;}
                        a=k/rate;
                        if constexpr(mode==Delta)a=float(rng.open()<a);
                    }
                    if(!shadow && a>0)L=add(L,mul(air(s,eye,rd,u,mul(j,1.f/k)),T*a));
                    T*=1.f-a;
                    if(T==0)break;
                }
                float next=mode==March?cursor+ds:u;
                cursor=next>cursor?next:nextafterf(cursor,end);
            }
        }
        t=end;
    }
    trans=mul(trans,T);
    return add(L,mul(back,T));
}
VL float3 composite(const void* ptr,float3 eye,float3 rd,float dist,float3 c,float jitter,float3* trans=nullptr){
    RNG rng{0}; float3 tr;
    auto L=walk<March,false>((const Scene*)ptr,eye,rd,dist,c,jitter,tr,rng,nullptr);
    if(trans)*trans=tr;
    return L;
}
VL float3 transport(const void* ptr,float3 eye,float3 rd,float dist,float jitter,float3& tr){
    return vl39::composite(ptr,eye,rd,dist,v(0),jitter,&tr);
}
VL float cloudShadow(const void* ptr,float3 p){
    if(!ptr)return 1;
    auto s=(const Scene*)ptr;
    RNG rng{0}; float3 tr;
    walk<March,true>(s,p,sun(),1.e5f,v(0),.5f,tr,rng,nullptr);
    return cloudOnly(s,p)*regionalSun(s,p)*tr.x;
}
#undef VL
}
