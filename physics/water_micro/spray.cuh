#pragma once
#include "micro.cuh"
namespace wm26 {
// Small unresolved clear bodies. The incident sky and refracted surroundings
// are supplied by the caller. Projection is evaluated in solid angle.
__device__ __forceinline__ float3 sprayLight(int phase,float3 d,float3 n,float3 l,
    float3 incoming,float3 reflected,float3 transmitted,float sunVisibility,float fp){
    float c=clip(-d.x*n.x-d.y*n.y-d.z*n.z);
    float3 F=fresnel(c);
    // Incoherent sum from the two air/water interfaces of a sheet or bubble.
    F={2*F.x/(1+F.x),2*F.y/(1+F.y),2*F.z/(1+F.z)};
    float3 r={d.x+2*c*n.x,d.y+2*c*n.y,d.z+2*c*n.z};
    float a=phase==0?.027f:.059f;
    float variance=a*a+.0012f*clip(fp*740.f);
    float lobe=expf((clip(r.x*l.x+r.y*l.y+r.z*l.z)-1)/variance)/(.5f+2*variance*80);
    float glint=58.f*lobe*sunVisibility;
    reflected.x+=glint*incoming.x;reflected.y+=glint*incoming.y;reflected.z+=glint*incoming.z;
    float3 result=interfaceRGB(transmitted,reflected,F);
    float bubble=phase==2?.31f:(phase==0?.029f:.064f);
    return blend3(result,scaled(incoming,.49f),bubble);
}
}
