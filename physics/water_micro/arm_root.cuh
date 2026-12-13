#pragma once
#include "water.cuh"
namespace wm26 {
// The arm is a supplement to #03's paddle blades. Only the few rays
// within 34 mm of a rising arm need an extra surface sample.
static __device__ __forceinline__ void armRoot(const float4* grid,float3 o,
        float3 d,float time,float pixel,float& t,float4& q){
    float3 p={o.x+d.x*t,o.y+d.y*t,o.z+d.z*t};
    if(!grid||!armLip(p,t*pixel,q))return;
    float den=d.y-d.x*q.y-d.z*q.z;
    if(den>=-.04f)return;
    float step=fmaxf(-.025f,fminf(.025f,(q.x-p.y)/den));
    if(t+step<=0)return;
    t+=step;
    p={o.x+d.x*t,o.y+d.y*t,o.z+d.z*t};
    q=ohio::surface(grid,p.x,p.z,time,pixel*t);
    armLip(p,t*pixel,q);
}
}
