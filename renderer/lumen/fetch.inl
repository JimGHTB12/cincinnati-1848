#pragma once
#include "wind_model.h"
#include "slope.inl"
// Modulate the short-wave optical slope spectrum. The long waves, wakes,
// hull contact field, messenger and runup keep their solved displacements.
namespace fetch48 {
struct Surface { V n,cov; float foam; };
RT_DEVICE float4 response(V p,float north){
 float u=fminf(airWater::Width-1.000245f,fmaxf(0.f,p.x+768.f));
 float v=fminf(airWater::Height-1.000062f,fmaxf(0.f,-p.y-north));
 int i=int(u),j=int(v);
 return ohio::rect(sc.wind_fetch,i,j,airWater::Width,u-i,v-j);
}
RT_DEVICE void strain(float4 &q,float2 basis,float amp,float gain,float dx,float dz){
 q.y+=amp*((basis.x*gain-1.f)*dx-basis.y*gain*dz);
 q.z+=amp*((basis.x*gain-1.f)*dz+basis.y*gain*dx);
}
RT_DEVICE Surface resolve(V p,float fp,float4 wave){
 float4 flow=ohio::hydro(sc.river,p.x,-p.y);
 float4 k=ohio::bank(sc.river,p.x);
 float shelter=ohio::shelter(p.x,-p.y,fminf(-p.y-k.x,k.y+p.y),sc.time);
 float openFraction=ohio::runupPatch(sc.river,p.x,-p.y)?1-ohio::swashWeight(p.x,-p.y,k.y):1.f;
 float4 env=sc.wind_fetch?response(p,k.x):make_float4(1,1,1,0);
 float2 cs=make_float2(cosf(env.w),sinf(env.w));
 // The top two gravity bands have already entered the normal via
 // surface(). Apply only the rotated difference at their exact bandwidth.
 if(sc.wind_fetch){
    #pragma unroll
    for(int i=2;i<=3;i++){
       float w=1.f-ohio::fade(fp*(33.f/ohio::period(i)));
       if(w>.001f){
          float4 part=ohio::tile(sc.river+ohio::AREA,i,p.x,-p.y);
          strain(wave,cs,shelter*w*openFraction,i==2?env.x:env.y,part.y,part.z);
       }
    }
 }
 float film=0,foam=wave.w;
 float depthFactor=.68f+.32f*wm26::ramp(0,.6f,flow.z);
 if(fp<=.045f){
   float4 edge=ohio::hullBand(sc.river,p.x,-p.y);
   auto tracer=wm26::tracer(p.x,-p.y,sc.time,flow.x,flow.y,edge.x,wave.w,fp);
   auto cap=wm26::capillaries(p.x,-p.y,sc.time,fp,tracer.film,depthFactor);
   film=sat(tracer.film);foam=tracer.foam;
   wave.y+=env.z*openFraction*(cs.x*cap.dx-cs.y*cap.dz);
   wave.z+=env.z*openFraction*(cs.y*cap.dx+cs.x*cap.dz);
 }
 V cov=0;
 if(sc.restoreSlopes){
    float env26=.56f+.69f*wm26::grain(.93f*(p.x+.62f*sc.time),.93f*(-p.y+.029f*sc.time),197);
    float capillary=depthFactor*(1-.83f*film)*env26*(1.f/sqrtf(.84091912245f));
    cov=missing(fp,shelter,capillary,env)*sq(openFraction);
 }
 return {internal(ohio::normal(wave)),cov,foam};
}
}
