#pragma once
// Drying on a receding bank. This is a material response to the water
// solver. It does not move the contact or create a second water surface.
#include "micro.cuh"
#ifdef __CUDACC__
#define WM26BANK __host__ __device__ __forceinline__
#else
#define WM26BANK inline
#endif
namespace wm26 {
struct Wash {
    float surface;    // instantaneous free surface, m above datum
    float depth;      // actual liquid column in the solver cell, m
    float crest;      // receding high-water elevation in world metres
    float age;        // seconds since the cell last held >0.5 mm
};
WM26BANK bool bankMaterial(int kind){
    return kind==2||kind==8||kind==19||kind==31;
}
WM26BANK Coat residue(float3 p,float3 n,int kind,Wash q,float fp,
                      float relief=0,float cavity=0){
    if(!bankMaterial(kind)||q.depth<0||q.age<0)return {};
    bool mud=kind==31||kind==19;
    float y=p.y+n.y*relief;
    float delta=y-q.crest;
    float fresh=y-q.surface;
    // A dry grid column may still carry an extrapolated surface. Require
    // actual water mass or a previously inundated cell before applying film.
    float live=ramp(.00009f,.00052f,q.depth);
    float known=ramp(60.f,54.f,q.age);
    float edgeFilter=fminf(.0027f,.084f*fmaxf(fp,0.f));
    if((known==0||delta>.033f+edgeFilter)&&(live==0||fresh>.009f+edgeFilter))return {};
    float fine=ramp(.012f,.0006f,fp);
    float cavityFill=clip(cavity-84.f*relief);
    float streak=grain((p.x+.38f*p.z)*8.5f,p.z*4.2f,8401);
    float gravel=grain(p.x*33.f+.48f*streak,p.z*42.f,7153);
    float sand=lerp1(.5f,grain(p.x*198,p.z*221.f,2184),fine);
    float pore=clip(.42f*streak+.31f*gravel+.27f*sand+.22f*cavityFill);
    float climb=(mud?.0035f:.0013f)+(mud?.019f:.0085f)*sqr(pore)+.003f*cavityFill;
    float freshContact=live*ramp(.0034f+edgeFilter,-.0005f-edgeFilter,fresh);
    float margin=known*ramp(climb+edgeFilter,-.0004f-edgeFilter,delta);
    float sheenReach=.00082f+.0026f*pore+.0018f*cavityFill;
    float slick=known*ramp(sheenReach+edgeFilter,-.0005f-edgeFilter,delta);
    // The last skim over the grains drains quickly. Retained water in
    // pores decays more slowly. These timescales are estimates.
    float up=clip(n.y);
    float hold=clip(.47f*pore+.23f*cavityFill+.30f*up);
    float filmTau=(mud?.32f:.16f)+(mud?2.48f:1.86f)*sqr(hold);
    float poreTau=(mud?13.f:7.f)+(mud?34.f:22.f)*hold;
    float wet=fmaxf(freshContact,margin*expf(-q.age/poreTau));
    float film=fmaxf(freshContact,slick*expf(-q.age/filmTau));
    return {clip(wet),clip(film),climb,0,0,0};
}
WM26BANK void bankFinish(Coat w,int k,float3& base,float& rough,float3& f0){
    if(w.saturation<=0)return;
    // module authors a wet sRGB tint on the mud. A k31 mark has already
    // taken its pore loss. Retain the supplied colour and vary its interface.
    float luma=.2126f*base.x+.7152f*base.y+.0722f*base.z;
    float remaining=k==31?0.f:(k==19?.305f:.515f)*ramp(.024f,.17f,luma);
    base=scaled(base,1-w.saturation*remaining);
    float floor=k==31?.103f:(k==19?.122f:.085f);
    float damp=lerp1(rough,fminf(rough,.305f),w.saturation);
    rough=lerp1(damp,fminf(damp,floor),w.film);
    f0=blend3(f0,fresnel(1),w.film);
}
} // wm26
#undef WM26BANK
