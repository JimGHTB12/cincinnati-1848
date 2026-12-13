#pragma once
// Insert after meniscus.inl in director/light, only when mat1848 is available.
#include "water.cuh"
#include "puddle.cuh"
namespace wm26 {
static __device__ __noinline__ void material26(const ::Hit& h,V p,V geo,float fp,
        mat1848::Surface& s,float height=0,float cavity=0){
    float3 P=toWorld(p),G=toWorld(geo);
    if(h.k==32){
        if(P.z>0.f)return; // cast droplets use a separate external layer
        // Separate lofted #07 beads from upward puddle faces by checking
        // the next surface. The support ray points down in internal space.
        auto bed=trace(p-Z*.00008f,-Z,.085f);
        if(bed.k==32||bed.d>.084f||G.y<.38f)return;
        s.wet=pooled(P,bed.d+.00008f,fp,s.albedo,s.roughness,s.f0,s.normal,sc.time,rgb(bed.c));
        return;
    }
    if(P.z<-.35f){
        if(h.k==8||h.k==2||h.k==19||h.k==31)
            s.wet=fmaxf(s.wet,dampRim(P,h.k,s.albedo,s.roughness,s.f0,cavity));
        return;
    }
    if(!sc.river||P.y>(h.yawl?.92f:.65f)||P.y<-.4f)return;
    float3 local=P;
    if(h.yawl){
        V offset=p-sc.origin;
        local={dot(offset,sc.bow),dot(offset,sc.up),dot(offset,sc.port)};
    }
    Coat w=wet(sc.river,P,local,G,h.k,sc.time,fp,s.albedo,s.roughness,s.f0,h.yawl,height,cavity);
    s.wet=fmaxf(s.wet,w.saturation);
    s.normal=coatNormal(s.normal,G,w,local.x+.731f*local.z,local.y,fp);
    if(h.yawl&&porous(h.k)){
        auto rinse=runoff(local,sc.time,fp);
        float3 a=toWorld(sc.bow),b=toWorld(sc.up);
        float m=.69f*rinse.side,r=.29f*rinse.bead;
        float3 n=s.normal;
        s.normal=norm({n.x+a.x*m+b.x*r,n.y+a.y*m+b.y*r,n.z+a.z*m+b.z*r});
    }
    if(h.k==5)s.metallic*=1-w.film;
}
} // wm26
