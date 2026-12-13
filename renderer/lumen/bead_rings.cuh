#pragma once
// Include wm26/return.cuh first. Works after either the frozen WM26
// headers or the isolated renderer. Generated tables are numeric impulses,
// ordered into small space-time blocks, with no runtime texture objects.
#include <cuda_runtime.h>
#ifdef __CUDACC__
#define R40 __host__ __device__ __forceinline__
#else
#define R40 inline
#endif
namespace sc40 {
struct BeadBlock {
    float t0,t1,x0,x1,z0,z1;
    int begin,end;
};
constexpr int eventBatch=12;
struct ReturnSet {
    const wm26::Landing* events;
    const BeadBlock* blocks;
    int nblocks;
    BeadBlock all;
};
R40 bool intersects(BeadBlock b,float x,float z,float t){
    if(t<=b.t0||t>=b.t1+.79f)return false;
    // x/z bounds enclose all centres across the full trajectory. This
    // conservative envelope also covers the pulse cutoff in return.cuh.
    float h=.07802f+.39f*fminf(.79f,t-b.t0);
    return x>=b.x0-h&&x<=b.x1+h&&z>=b.z0-h&&z<=b.z1+h;
}
R40 wm26::Wave sumRings(ReturnSet s,float x,float z,float t,float fp,float2 elongation={}){
    wm26::Wave value{};
    if(fp>=.012f||!intersects(s.all,x,z,t))return value;
    #pragma unroll 1
    for(int i=0;i<s.nblocks;i++){
        auto b=s.blocks[i];
        if(!intersects(b,x,z,t))continue;
        #pragma unroll 1
        for(int j=b.begin;j<b.end;j++){
            auto e=s.events[j];
            float age=t-e.time;
            if(age<=0||age>=.79f)continue;
            float X=x-e.x-age*e.driftX,Z=z-e.z-age*e.driftZ;
            float r2=X*X+Z*Z;
            if(r2>wm26::sqr(.078f+.39f*age))continue;
            // Project the camera's footprint ellipse onto the radial
            // wavenumber before the wavelength cutoff, even at grazing.
            float component=X*elongation.x+Z*elongation.y;
            float radial=fp*sqrtf(1+component*component/(r2+1e-12f));
            auto q=wm26::returnPulse(x,z,radial,wm26::Returning{
                e.x,e.z,age,e.radius,e.amplitude,e.depth,e.driftX,e.driftZ});
            value.h+=q.h;value.dx+=q.dx;value.dz+=q.dz;
        }
    }
    return value;
}
#ifdef SC40_BEAD_TABLE
#ifdef __CUDACC__
#define TABLE40 static __device__ __constant__
#else
#define TABLE40 static constexpr
#endif
#include SC40_BEAD_TABLE
#undef TABLE40
#ifdef __CUDACC__
static __device__ __noinline__
#else
inline
#endif
wm26::Wave lineReturns(float x,float z,float time,float fp,float2 elongation={}){
    return sumRings({tape40,groups40,int(sizeof(groups40)/sizeof(groups40[0])),extent40},x,z,time,fp,elongation);
}
#endif
}
#undef R40
