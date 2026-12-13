#pragma once
// Outgoing, narrow-band gravity-capillary wave packet at one returning
// droplet. Ring follows sc40::Ring's named fields, SI, world Y up.
// micro.cuh already included by water_micro/day.inl
#ifdef __CUDACC__
#define WMR __host__ __device__ __forceinline__
#else
#define WMR inline
#endif
namespace wm26 {
template<class Ring> WMR Wave returnPulse(float x,float z,float fp,const Ring& e){
    const float t=e.age;
    if(t<=0||t>=.79f||fp>=.012f||e.radius<=0||e.depth<=0)return {};
    float dx=x-e.x-e.driftX*t,dz=z-e.z-e.driftZ*t;
    float r2=dx*dx+dz*dz;
    if(r2>sqr(.078f+.39f*t))return {};
    // The drop radius sets the dominant wavelength. A finite-depth
    // correction uses tanh(kH) for both angular frequency and group speed.
    float k=fmaxf(135.f,fminf(483.f,.34f/e.radius));
    float s=k*e.depth;
    float h=s>7.f?1.f:tanhf(s);
    float a=gravity*k+tensionDensity*k*k*k;
    float da=gravity+3*tensionDensity*k*k;
    float dh=e.depth*(1-h*h);
    float root=sqrtf(a*h);
    float group=.5f*(da*h+a*dh)/root;
    float second=(3*tensionDensity*k*h+da*dh-a*e.depth*h*dh-group*group)/root;
    // Gaussian bandwidth spreads according to the second derivative of
    // omega. Geometric spreading conserves leading-order radial wave action.
    float initial=2.17f/k;
    float width=sqrtf(initial*initial+sqr(second*t/initial));
    float r=sqrtf(r2+sqr(.65f*e.radius)),center=group*t;
    float dist=r-center;
    if(fabsf(dist)>4.f*width)return {};
    float decay=expf(-2.f*2.8e-6f*k*k*t-.5f*sqr(dist/width));
    float spread=initial/sqrtf((center+initial)*width);
    float filter=ramp(3.2f,.72f,k*fp)*ramp(.012f,.006f,fp);
    float amplitude=e.amplitude*decay*spread*filter*ramp(0,.008f,t)*ramp(.79f,.42f,t);
    float phase=k*r-root*t-.125f*tau;
    float c=cosf(phase);
    float slope=amplitude*(-k*sinf(phase)-dist*c/(width*width))/r;
    return {amplitude*c,slope*dx,slope*dz};
}
struct Landing {
    float x,z,time,radius,amplitude,depth,driftX,driftZ;
};
struct Returning {
    float x,z,age,radius,amplitude,depth,driftX,driftZ;
};
// This finite packet list belongs only to #26's inspection-bow model.
// With a #40 splash call returnPulse on its active rings directly.
#ifdef WM26_BOW_RETURNS
#ifdef __CUDACC__
static __device__ __constant__ const Landing landings[]={
#else
static constexpr Landing landings[]={
#endif
#include "returns.inl"
};
#ifdef __CUDACC__
__device__ __noinline__
#else
inline
#endif
Wave returnField(float x,float z,float t,float fp){
    Wave sum={};
    if(t<17||t>18.30f||fp>=.012f||x<48.75f||x>54||z<29.f||z>32.5f)return sum;
    #pragma unroll 1
    for(auto e:landings){
        Returning ring={e.x,e.z,t-e.time,e.radius,e.amplitude,e.depth,e.driftX,e.driftZ};
        auto w=returnPulse(x,z,fp,ring);
        sum.h+=w.h;sum.dx+=w.dx;sum.dz+=w.dz;
    }
    return sum;
}
#endif
}
#undef WMR
