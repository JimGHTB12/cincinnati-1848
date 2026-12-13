#pragma once
// Include after the canonical mat1848 v5c (or compatible) materials.cuh.
// No new coefficient table. Evaluate both color and normal at the same hit.
#include "surface.cuh"
namespace md25 {
struct Transfer {
    float visibility=1, height=0, cavity=0, dt=0;
};
}
#if __has_include("pores.cuh") && !defined(MD25_NO_PORES)
#include "pores.cuh"
#define MD25_HAVE_PORES
#endif
namespace md25 {
struct Shaded {
    mat1848::Surface surface;
    Transfer hit;
};
#if defined(__CUDACC__) || defined(__CUDACC_RTC__)
#define MD25_CALL static __device__ __noinline__
#else
#define MD25_CALL static inline
#endif
// Out-of-line so a march does not replicate the entire shader per step.
MD25_CALL mat1848::Surface sample(int kind,float3 p,float3 n,float3 v,float3 base,float fp,unsigned seed){
    return mat1848::shade(kind,p,n,v,base,fp,seed);
}
struct World {
    int kind;
    float3 p,n,v,base;
    float fp;
    unsigned seed;
    MD25_CALL mat1848::Surface eval(const World& w,float3 delta){
        using namespace mat1848;
        return sample(w.kind,add(w.p,delta),w.n,w.v,w.base,w.fp,w.seed);
    }
};
MD25_FN float cutoff(int m){
    if(m==1)return .0024f;
    if(m==33||m==34||m==8||m==2||m==20)return .00125f;
    if(m==3||m==36||m==18||m==4)return .00077f;
    if(m==5||m==10||m==12||m==21||m==22)return .00046f;
    return 0;
}
// Compact path for the main renderer. Evaluate canonical H once and use
// its tangent plane for a safeguarded Newton step. At sharp joints the
// tangent approximation can cross the wrong lip, so explicitly bracket.
template<class F>
#if defined(__CUDACC__) || defined(__CUDACC_RTC__)
__device__ __noinline__
#endif
Shaded resolve(F f,int kind,float3 n,float3 v,float3 l,float fp,float edge=1.e6f,int quality=0){
    using namespace mat1848;
    Shaded out={F::eval(f,grey(0)),{}};
    float nv=dp(n,v),nl=dp(n,l);
    float end=cutoff(kind);
    if(fp>=end||nv<.055f||edge<=0.f)return out;
    float w=smooth((end-fp)/(.6f*end))*smooth((nv-.055f)/.115f);
    float3 ray=add(scale(v,1.f/nv),scale(n,-1.f));
    float len=sqrtf(dp(ray,ray));
    // A deliberately short interval for the real-time path. Expand the
    // signed range in reference mode to include the v5c distribution tails.
    float bound=kind==1?.009f:kind==18?.005f:kind==10?.0035f:.003f;
    if(quality>0){
        if(kind==1)bound=.019f;
        if(kind==33||kind==34||kind==10)bound=.013f;
        if(kind==2||kind==8)bound=.009f;
        if(kind==18)bound=.007f;
    }
    float clip=fminf(bound,edge/fmaxf(.001f,len));
    w*=smooth(clip/bound);
    if(w<=0)return out;
    float h0=out.surface.height;
    float den=dp(out.surface.normal,v)/(nv*fmaxf(.2f,dp(out.surface.normal,n)));
    float z=w*h0/fmaxf(.68f,1.f+w*(den-1.f));
    z=fminf(clip,fmaxf(-clip,z));
    bool brick=kind==1;
    float3 pos=scale(ray,z);
    if(len>1.e-5f&&(quality>0||(brick&&(fabsf(h0)>.002f||den<.7f||len>1.25f)))){
        int count=quality>0?quality:7;
        float lo=-clip*w,hi=clip*w;
        float start=hi;
        for(int i=1;i<=count;i++){
            float t=start-2.f*start*(float(i)/count);
            if(t<=w*F::eval(f,scale(ray,t)).height){lo=t;break;}
            hi=t;
        }
        for(int i=0;i<(quality>0?7:3);i++){
            float t=.5f*(lo+hi);
            if(t<=w*F::eval(f,scale(ray,t)).height)lo=t;else hi=t;
        }
        z=.5f*(lo+hi);pos=scale(ray,z);
    }
    if(len>1.e-5f&&(quality>0||fabsf(z)*len>.035f*fp))
        out.surface=F::eval(f,pos);
    else if(len>1.e-5f){
        // Do not move the microshadow origin if the color lookup was skipped.
        z=0.f;pos=grey(0.f);
    }
    out.hit.height=w*out.surface.height;
    out.hit.dt=-z/nv;
    // Negative height is a depression proxy. Only the separate sub-pore
    // mask reports localized pit coverage. Do not multiply AO by it.
    out.hit.cavity=clamp01(-out.hit.height/bound);
    if(nl<=.015f||nl>.9999f||dp(out.surface.normal,l)<=0.f)return out;
    if(!quality&&!brick&&nl>.46f)return out;
    float3 tangent=add(l,scale(n,-nl));
    float reach=fminf((clip*w-out.hit.height)/nl,
                fminf(.034f,(edge-len*fabsf(z))/sqrtf(dp(tangent,tangent))));
    if(reach<=0)return out;
    int taps=quality?16:brick?5:2;
    for(int i=1;i<=taps;i++){
        // The ceiling itself cannot occlude, omit that endpoint.
        float u=float(i)/(taps+1);
        float d=reach*u*(.26f+.74f*u);
        float h=w*F::eval(f,add(pos,scale(tangent,d))).height;
        float width=.00465f*d+.12f*fp+.000002f;
        float clear=out.hit.height+nl*d+.055f*fp-h;
        out.hit.visibility=fminf(out.hit.visibility,smooth(.5f+.5f*clear/width));
        if(!out.hit.visibility)break;
    }
    return out;
}
// For slate without a v5c field and moving untextured linen, supply only
// the missing microstructure. Require rest UV for moving cloth.
MD25_FN void supplement(mat1848::Surface& s,int kind,mat1848::Plane pl,float3 n,float3 v,float3 l,
                       float fp,unsigned seed,Transfer& t,float edge=1.e6f){
    using namespace mat1848;
    Chart c={kind,seed,fp,true};
    // The canonical planar chart is a projection on pitched roofs.
    // Use the tangential component before projecting into its coordinates.
    float3 vt=add(v,scale(n,-dp(n,v))),lt=add(l,scale(n,-dp(n,l)));
    auto q=query(c,pl.x,pl.y,{dp(pl.u,vt),dp(pl.v,vt),dp(n,v)},
                 {dp(pl.u,lt),dp(pl.v,lt),dp(n,l)},edge);
    auto r=trace(q,Field25{c},{8,3,5,.00004f});
    compose(s,pl,n,c,r);
    t={r.visibility,r.height,r.cavity,r.dt};
}
MD25_CALL Shaded shade(int kind,float3 p,float3 n,float3 v,float3 l,float3 base,float fp,
                       unsigned seed=0,float edge=1.e6f,int quality=0){
    using namespace mat1848;
#if !defined(M48_SCAN_MODELS) || M48_SCAN_MODELS < 20
    if(kind==20){
        Shaded out={sample(kind,p,n,v,base,fp,seed),{}};
        supplement(out.surface,kind,plane(p,n),n,v,l,fp,seed,out.hit,edge);
        return out;
    }
#endif
    World f={kind,p,n,v,base,fp,seed};
    auto out=resolve(f,kind,n,v,l,fp,edge,quality);
#ifdef MD25_HAVE_PORES
    if((kind==33||kind==34)&&fp<.000994f&&edge>.0005f){
        float3 delta=scale(add(v,scale(n,-dp(n,v))),-out.hit.dt);
        addPores(out.surface,plane(add(p,delta),n),n,v,l,fp,seed,kind==34,out.hit);
    }
#endif
    return out;
}
}
#undef MD25_CALL
