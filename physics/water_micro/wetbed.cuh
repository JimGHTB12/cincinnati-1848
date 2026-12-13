#pragma once
// The shallow path terminates on resolved geometry. Use the same water and
// sediment coefficients as the deep, two-layer river model. World Y is up.
#include "water.cuh"
#include "../river_sim/submerged.cuh"
namespace wm26 {
struct Below {
    float3 ray,light;
    float mu,ml,phase;
};
__device__ __forceinline__ Below under(float3 view,float3 n,float3 sun){
    float3 d=ohio::refractBelow(view,n);
    float3 l=ohio::refractBelow(scaled(sun,-1),n);
    // Both d and l point down. The returning photon travels along -d.
    float mu=fmaxf(.15f,-d.y),ml=fmaxf(.15f,-l.y);
    float c=fminf(1.f,fmaxf(-1.f,-(l.x*d.x+l.y*d.y+l.z*d.z)));
    return {d,scaled(l,-1),mu,ml,ohio::hg(c,.87f)};
}
__device__ __forceinline__ float3 returnPath(Below ray,float3 pigment,
        float distance,float depth,float suspension,float3 incident){
    float height=distance*ray.mu;
    auto s=ohio::column(fmaxf(depth,height),suspension);
    s.lower=fmaxf(0.f,height-s.upper);
    s.upper=fminf(height,s.upper);
    auto a=absorption();
    return {
        incident.x*ohio::underBand(a.x+.035f,.198f,5.45f,ray.mu,ray.ml,ray.phase,s,pigment.x),
        incident.y*ohio::underBand(a.y+.075f,.440f,5.27f,ray.mu,ray.ml,ray.phase,s,pigment.y),
        incident.z*ohio::underBand(a.z+.188f,1.19f,4.72f,ray.mu,ray.ml,ray.phase,s,pigment.z)};
}
}
