#pragma once
#include "spectra.cuh"
namespace atm1848 {
// Spherical clear-air transport in the same radiance units as the surface BSDF.
// Solve five diffuse orders in altitude, including Lambertian ground feedback.
// Solar azimuth is the local +X axis in this calculation. The single scatter
// uses the full HG and dipole phases. Diffuse transport retains the first two
// angular moments. Its broad aerosol lobe 3/4 (1+cos theta)^2 stays nonnegative.
constexpr int heights=64;
constexpr float radiusEarth=6371000.f, topAir=85000.f;
struct Angular {
    float3 mean, x, y, xx, yy, xy, ground;
};
__device__ float3 exneg(float3 t){return make_float3(__expf(-t.x),__expf(-t.y),__expf(-t.z));}
__device__ float3 directAt(float3 r,float3 m,const Bands& w){
    float3 tau=add(mul(sub(r,w.kr),8000.f),mul(sub(m,w.km),1100.f));
    return rgb(w.sun,exneg(mul(tau,1.f/sun().y)));
}
__device__ void observe(float4& dst,float3 L,const Bands& w){
    float3 u=make_float3(dot3(L,w.r),dot3(L,w.g),dot3(L,w.b));
    dst=make_float4(dst.x+u.x,dst.y+u.y,dst.z+u.z,0.f);
}
__device__ float3 diffuseSource(const Angular& a,float x,float y,float3 r,float3 m){
    float z2=fmaxf(0.f,1.f-x*x-y*y);
    float3 c=add(mul(a.mean,z2),add(mul(a.xx,x*x-z2),add(mul(a.yy,y*y-z2),mul(a.xy,2.f*x*y))));
    float3 even=mul(add(a.mean,c),.75f);
    float3 odd=mul(add(mul(a.y,y),mul(a.x,x)),1.5f);
    return add(rgb(even,r),rgb(add(even,odd),mul(m,.946f)));
}
__device__ float3 integrateAir(float y,float mu,float h0,const Angular* a,const Bands& w){
    const float R=radiusEarth+h0, b=y*R;
    float D=(topAir-h0)*(2.f*radiusEarth+topAir+h0);
    float distance=sqrtf(b*b+D)-b;
    float ground=h0*(2.f*radiusEarth+h0);
    bool hitGround=b<0.f && b*b>ground;
    if(hitGround)distance=ground/(sqrtf(b*b-ground)-b);
    float3 T=v(1.f),result=v(0.f);
    float phaseR=.1875f*(1.f+mu*mu);
    float phaseM=.25f*(.90f*phase4(.81f,mu)+.10f*phase4(-.21f,mu));
    float x=(mu-sun().y*y)*rsqrtf(1.f-sun().y*sun().y);
    x=copysignf(fminf(fabsf(x),sqrtf(fmaxf(0.f,1.f-y*y))),x);
    // Quadratic distance spacing puts more samples in the dense near-surface air.
    constexpr int N=96;
    for(int i=0;i<N;++i){
        int k=hitGround ? N-1-i:i;
        float dt=distance*(2*k+1)/(N*N);
        float l=distance*(k*k)/(N*N)+.5f*dt;
        if(hitGround)l=distance-l;
        float delta=l*(l+2.f*b);
        float h=fmaxf(0.f,h0+delta/(sqrtf(R*R+delta)+R));
        float3 r=mul(w.kr,__expf(-h/8000.f)), m=mul(w.km,__expf(-h/1100.f));
        float3 tau=mul(add(r,m),dt);
        float3 j=rgb(directAt(r,m,w),add(mul(r,phaseR),mul(m,phaseM*.946f)));
        float u=(heights-1)*sqrtf(sat(h/topAir));
        int k0=min(heights-2,int(u));
        float3 d0=diffuseSource(a[k0],x,y,r,m),d1=diffuseSource(a[k0+1],x,y,r,m);
        j=add(j,mix3(d0,d1,u-k0));
        float3 halfT=exneg(mul(tau,.5f));
        result=add(result,rgb(T,mul(rgb(halfT,j),dt)));
        T=rgb(T,rgb(halfT,halfT));
    }
    if(hitGround){
        float3 light=add(mul(w.sun,sun().y),a[0].ground);
        result=add(result,rgb(T,rgb(w.ground,light)));
    }
    return result;
}
__global__ void clearOrders(Angular* dst,const Angular* src,Bands w){
    int i=threadIdx.x, level=blockIdx.x;
    float s=float(level)/(heights-1);
    float y=(i+.5f)/128.f-1.f;
    float x=__cosf(2.39996323f*i)*sqrtf(1.f-y*y);
    float mu=sun().y*y+x*sqrtf(1.f-sun().y*sun().y);
    float3 L=mul(integrateAir(y,mu,topAir*s*s,src,w),1.f/256.f);
    __shared__ Angular a[256];
    a[i]={L,mul(L,x),mul(L,y),mul(L,x*x),mul(L,y*y),mul(L,x*y),mul(L,4.f*fmaxf(0.f,y))};
    __syncthreads();
    for(int d=128;d>0;d/=2){
        if(i<d){
            auto& b=a[i];auto c=a[i+d];
            b.mean=add(b.mean,c.mean);b.x=add(b.x,c.x);b.y=add(b.y,c.y);
            b.xx=add(b.xx,c.xx);b.yy=add(b.yy,c.yy);b.xy=add(b.xy,c.xy);b.ground=add(b.ground,c.ground);
        }
        __syncthreads();
    }
    if(i==0)dst[level]=a[0];
}
// Local angular source for short segments through humid air and soot.
// Use the full vertical direction range, including reflected/downward paths.
__global__ void localOrders(float4* dst,const Angular* src,Bands w){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    float x=2.f*(i%64)/63.f-1.f;
    float y=2.f*((i/64)%64)/63.f-1.f;
    x=copysignf(fminf(fabsf(x),sqrtf(fmaxf(0.f,1.f-y*y))),x);
    bool molecular=i<4096;
    float3 L=diffuseSource(src[0],x,y,v(molecular?1.f:0.f),v(molecular?0.f:1.f));
    observe(dst[i],L,w);
}
__global__ void initSky(float4* sky,int size,const Angular* orders,Bands w){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=size*size)return;
    float a=((i%size)+.5f)/size;
    float b=((i/size)+.5f)/size;
    float3 L=integrateAir(a*a,1.f-2.f*b*b,0.f,orders,w);
    observe(sky[i],L,w);
}
}
