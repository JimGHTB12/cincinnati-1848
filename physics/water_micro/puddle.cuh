#pragma once
#include "micro.cuh"
namespace wm26 {
struct Boundary {short west,east,front,back,start;float stage;};
struct Interval {short left,right;};
#ifdef __CUDACC__
#define WMPOOL static __device__ __constant__ const
#define WMPOOLFN __device__ __forceinline__
#else
#define WMPOOL static constexpr
#define WMPOOLFN inline
#endif
#include "shorelines.inl"
#undef WMPOOL
struct PoolEdge {float distance,stage;};
WMPOOLFN PoolEdge closestPool(float3 p){
    PoolEdge out={.327f,0};
    if(p.x< -42.60f||p.x>43.79f||p.z< -114.88f||p.z> -3.25f)return out;
    float x=64*p.x,z=-64*p.z;
    #pragma unroll 1
    for(unsigned i=0;i<sizeof(basins)/sizeof(Boundary);++i){
        Boundary b=basins[i];
        if(x<b.west-21||x>b.east+21||z<b.front-21||z>b.back+21||fabsf(p.y-b.stage)>.15f)continue;
        int lo=int(fmaxf(b.front,ceilf(z-21))),hi=int(fminf(b.back,floorf(z+21)));
        for(int row=lo;row<=hi;++row){
            int bucket=b.start+row-b.front;
            for(int j=rowStart[bucket];j<rowStart[bucket+1];++j){
                Interval s=runs[j];
                float dx=fmaxf(0,fmaxf(s.left-x,x-s.right));
                float d=sqrtf(dx*dx+sqr(row-z))/64.f;
                if(d<out.distance)out={d,b.stage};
            }
        }
    }
    return out;
}
// A submillimetre film loses its continuous specular interface to fines
// and protruding pores. Deep water retains full dielectric F0. Bed distance
// is traced at the actual point, never inferred from screen luminance.
WMPOOLFN float pooled(float3 p,float bedDepth,float fp,float3& base,float& rough,float3& f0,float3& n,float t=0.f,float3 bed=float3{.185f,.126f,.066f}){
    float dirt=grain(16*p.x,21*p.z,118);
    float silt=grain(53*p.x+2*dirt,79*p.z,729);
    float depth=fmaxf(0,bedDepth);
    // Keep a little of the actual submerged cobble colour, especially at
    // the contact. The finest grains break through a very thin film.
    float grainTop=.00023f+.00185f*sqr(silt)+.00093f*sqr(dirt);
    float cover=ramp(grainTop-.00046f,grainTop+.0025f,depth);
    float bank=ramp(.016f,.0008f,depth);
    float3 fines=scaled({.083f,.056f,.027f},.57f+.47f*dirt+.42f*silt);
    float3 bottom=blend3(scaled(bed,.44f+.19f*dirt),fines,.28f+.51f*silt);
    float3 suspension=blend3(fines,{.040f,.033f,.017f},.64f);
    base=blend3(bottom,suspension,1-expf(-depth*58.f));
    rough=lerp1(.31f+.17f*dirt,.085f+.065f*bank+.035f*silt,cover);
    f0=blend3({.031f,.027f,.023f},fresnel(1),cover);
    auto w=capillaries<true>(p.x,p.z,t,fp,.54f,.33f*cover);
    float scale=(.016f+.082f*bank)*ramp(.025f,.001f,fp);
    float grainX=grain(106*p.x,84*p.z,142)-.5f;
    float grainZ=grain(95*p.x,127*p.z,781)-.5f;
    n=norm({n.x+scale*(silt-.5f+.47f*grainX)-w.dx,n.y,n.z+scale*(dirt-.5f+.51f*grainZ)-w.dz});
    return cover;
}
WMPOOLFN float dampRim(float3 p,int kind,float3& base,float& rough,float3& f0,float cavity=0){
    if(kind!=8&&kind!=2&&kind!=19&&kind!=31)return 0;
    PoolEdge b=closestPool(p);
    if(b.distance>=.327f)return 0;
    float pore=grain(26*p.x,34*p.z,946);
    float patch=grain(5*p.x,7*p.z,195);
    float joint=grain(11*p.x+.78f*pore,15*p.z+patch,712);
    float sponge=clip(.42f*patch+.29f*pore+.49f*joint+.23f*cavity);
    float reach=.084f+.238f*sponge;
    float distance=fmaxf(0,b.distance-.008f);
    float band=ramp(reach,.009f,distance)*ramp(.082f+.063f*sponge,.015f,p.y-b.stage);
    float w=clip(band*(.71f+.57f*sponge));
    float skin=ramp(.69f,.94f,w+.21f*joint);
    // A dark earthen transfer already includes pore absorption.
    float value=.2126f*base.x+.7152f*base.y+.0722f*base.z;
    float loss=kind==31?0.f:(kind==19?.46f:.57f)*ramp(.027f,.137f,value);
    base=scaled(base,1-w*loss);
    rough=lerp1(rough,.276f+.076f*pore-.19f*skin,w);
    f0=blend3(f0,fresnel(1),.83f*w);
    return w;
}
#undef WMPOOLFN
}
