#pragma once
// Include after meniscus.inl. Hit and V are the director/day types.
#include "canonical.cuh"
namespace md25 {
struct Yawl {
    V p,g,d,base;
    U k;
    float fp;
    static __device__ __noinline__ mat1848::Surface eval(const Yawl& f,float3 delta){
        return boatWood(f.p+internal(delta),f.g,f.d,f.k,f.base,f.fp);
    }
};
static __device__ __noinline__ mat1848::Surface primary(const ::Hit& h,V p,V g,V d,V sun,float fp,
                                                       bool enabled,Transfer& t){
    float3 N=toWorld(g),P=toWorld(p),Vw=toWorld(-d),L=toWorld(sun),base=::rgb(h.c);
    // Preserve the specialist lens/camera and #28 rest overrides.
    bool camera=P.x>290&&P.x<292&&P.y>19&&P.y<21&&P.z>509&&P.z<512;
#ifdef MD25_SIGNED_REST
    // #28 owns the living-person fabric model on director/light.
    enabled=enabled&&h.k!=21&&h.k!=22;
#endif
    bool active=enabled&&!camera&&fp<cutoff(h.k);
    if(h.yawl){
        if(!active)return boatWood(p,g,d,h.k,base,fp);
        Yawl f={p,g,d,base,h.k,fp};
        auto a=resolve(f,h.k,N,Vw,L,fp);
        t=a.hit;return a.surface;
    }
    if(!active)return sample(h.k,P,N,Vw,base,fp,0);
    // The v5d freight charts already carry one scan-derived weave.
    bool rest=h.k==21||h.k==22;
#if !defined(M48_SCAN_MODELS) || M48_SCAN_MODELS < 20
    rest=rest||(h.k==10&&h.axis);
#endif
    if(rest){
        auto s=sample(h.k,P,N,Vw,base,fp,0);
        if(h.axis){
            V T=decodeUnit(h.axis);T=T-g*dot(T,g);
            if(dot(T,T)>1.e-7f){
                T=unit(T);
                V B=cross(T,g);
#ifdef MD25_SIGNED_REST
                B=cross(g,T);
                if((dot(h.ng,g)<0)^bool(h.axis&(1u<<30)))B=-B;
#endif
                mat1848::Plane pl={toWorld(T),toWorld(B),h.u,h.v};
                supplement(s,h.k,pl,N,Vw,L,fp,0,t);
            }
        }
        return s;
    }
    auto a=md25::shade(h.k,P,N,Vw,L,base,fp);
    t=a.hit;return a.surface;
}
}
