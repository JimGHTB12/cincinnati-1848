#pragma once
#if __has_include("verified_cast_b.h")
#include "verified_cast_b.h"
#include "line_pulse40.cuh"
#define SC40_BEAD_TABLE "tape.inl"
#include "bead_rings.cuh"
#undef SC40_BEAD_TABLE
#endif
// Path continuation at grazing incidence. This uses the same time, wake
// state and spatial filter as the primary root; the ray can intercept a
// second crest on its way to a hull or to the sky. All dimensions in metres.
__device__ __noinline__ float4 crestSample(V p,float fp){
 return ohio::surface(sc.river,p.x,-p.y,sc.time,fp);
}
struct Reentry{float s;float4 water;};
__device__ __noinline__ Reentry waveCrossing(V p,V d,float limit,float angle,float fp){
 Reentry miss={0,{}};
 if(!sc.river||d.z>.162f||limit<.0005f)return miss;
 // Exit once well above the tallest local hull/impact disturbance.
 float ceiling=.155f;
 float maxS=fminf(limit,36.f);
 if(d.z>0.f)maxS=fminf(maxS,(ceiling-p.z)/d.z);
 if(maxS<=.0003f)return miss;
 // At large ranges, sample only scales present in the cone. The other
 // spatial bands contribute variance to the solar reflection lobe.
 float spacing=fminf(.034f,fmaxf(.00037f,fp*.18f));
 float a=0,fa=.00014f,b=spacing;
 float4 w={};
 #pragma unroll 1
 for(int j=0;j<26&&a<maxS;j++){
   b=fminf(b,maxS);
   V q=p+d*b;
   if(q.z>ceiling&&d.z>0.f)break;
   float4 bank=ohio::bank(sc.river,q.x);
   if(-q.y<bank.x-.25f||-q.y>bank.y+.4f)return miss;
   w=crestSample(q,fp+b*angle);
   float fb=q.z-w.x;
   if(fb<=0.f){
     // Secant refinement with an interior safeguard at grazing angles.
     #pragma unroll 1
     for(int k=0;k<5&&b-a>.000018f;k++){
        float s=mix(a,b,fminf(.93f,fmaxf(.07f,fa/(fa-fb))));
        V test=p+d*s;
        float4 x=crestSample(test,fp+s*angle);
        float f=test.z-x.x;
        if(f>0){a=s;fa=f;}else{b=s;fb=f;w=x;}
     }
     return {b,w};
   }
   // High-frequency slopes are spatially bounded by the cone. The
   // local directional derivative protects short waves running at us.
   float slope=w.y*d.x-w.z*d.y;
   float bound=fmaxf(slope+.034f,.086f+.07f*(1-S(.001f,.018f,fb)));
   float step=fb/fmaxf(.009f,bound-d.z);
   float largest=fmaxf(spacing,.5f*b+.006f);
   a=b;fa=fb;
   b+=fmaxf(spacing,fminf(largest,step));
 }
 return miss;
}
struct WaterPath{V add;float weight;V o,d;Hit end;float travel;};
// Use the local capillary slope only when its illuminated side is visible.
// On masked facets the resolved surface supplies the geometric normal.
RT_DEVICE V visibleNormal(float4 sample,V n,V d){
 if(dot(n,d)<-.00005f)return n;
 V g=internal(ohio::normal(sample));
 if(dot(g,d)<-.00005f)return g;
 return unit(g-d*(dot(g,d)+.0001f));
}
__device__ __noinline__ WaterPath crestPath(V p,V d,float4 sample,V sun,float angle,float fp,U&seed,bool direct,float maxDistance,float4 xi={}){
 V added=0;float weight=1,travel=0;
 U slopeSeed=hash32(seed^0xe623410bu);
 Hit h={};
 #pragma unroll 1
 for(int interaction=0;interaction<5;interaction++){
   float4 optical=sample;
#ifdef CINE_CAST_B
   // Secondary contacts only. Incoming beads and the line retain their
   // original impact, volume, pressure and geometric contact surfaces.
   if(fp<.012f&&sc.time>=sc40::extent40.t0&&sc.time<=sc40::extent40.t1+.79f){
      float factor=1.f/fmaxf(.002f,fabsf(dot(internal(ohio::normal(sample)),d)));
      auto ring=sc40::lineReturns(p.x,-p.y,sc.time,fp,{d.x*factor,-d.y*factor});
      optical.y+=ring.dx;optical.z+=ring.dz;
   }
#endif
   auto refined=fetch48::resolve(p,fp,optical);
   V n=visibleNormal(sample,refined.n,d);
   V resolved=n;
   if(sc.restoreSlopes){
     V cov=refined.cov;
     if(interaction||!direct)xi=fetch48::next(slopeSeed);
     n=fetch48::conditional(n,d,cov,xi,slopeSeed);
   }
   float foam=sat(refined.foam),mu=sat(-dot(n,d));
   V beam;
   V body=rippleScatter(p,n,d,sun,mu,foam,beam,seed,!direct,fp);
   added+=body*weight;
   if(direct||interaction){
      // Sun is already integrated over the band spread in unfilteredEnergy.
      // Use the resolved normal and angle exactly once for this term.
      float mu0=sat(-dot(resolved,d));
      float solar=weight*ohio::fresnel(mu0)*(1.f-foam);
      float flux=sc.wind_fetch?fetch48::solar(resolved,d,sc.sun,refined.cov):
                     unfilteredEnergy(p,fp,mu0,dot(reflect(d,resolved),sc.sun));
      added+=beam*(solar*flux);
   }
   weight*=ohio::fresnel(mu)*(1.f-foam);
   V reflected=reflect(d,n);
   if(weight<1.e-5f||interaction==4)break;
   // Height is taken at the actual intersection, rather than a tangent
   // plane which may be several centimetres off near the distant horizon.
   V origin=V(p.x,p.y,sample.x+.00015f);
   h=trace(origin,reflected,maxDistance);
   Reentry next=waveCrossing(origin,reflected,h.d,angle,fp);
   if(!next.s){
     if(reflected.z<0&&h.d>maxDistance)break;
     return {added,weight,origin,reflected,h,travel};
   }
   p=origin+reflected*next.s;d=reflected;
   fp+=next.s*angle;travel+=next.s;
   sample=next.water;p.z=sample.x;
 }
 h.d=-1;
 return {added,0,p,d,h,travel};
}
