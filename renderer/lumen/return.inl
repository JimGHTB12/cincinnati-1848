#pragma once
#define CW41_EXTERNAL_COMMON
#include "ms41.cuh"
#undef CW41_EXTERNAL_COMMON
// Optional angular extension of the Smith / Kulla-Conty closure. A second
// path for comparison, never an additive lobe on top of the first.
namespace walk48 {
namespace cw=mat1848::cw41;
RT_DEVICE float ratio(float4 a,float f){
 float s=fmaxf(0,1-a.x-a.y-a.z);
 return sat(a.x+f*(a.y+f*(a.z+f*s/(1+a.w*(1-f)))));
}
RT_DEVICE float pole(float4 a,float f){
 return f<=.25f?mix(a.x,a.y,sat((f-.04f)/.21f)):
     f<=.5f?mix(a.y,a.z,4*(f-.25f)):mix(a.z,a.w,2*(f-.5f));
}
RT_DEVICE float coord(float c,float a){
 return 64*(.88f*sqrtf(c*(1+a)/(c+a))+.12f*sqrtf(c));
}
RT_DEVICE float4 entry(float x,float y){
 return tex2D<float4>(sc.walkTable,(x+.5f)/131.f,(32*y+.5f)/33.f);
}
struct Escape {cw::Energy E;float4 high,azimuth;};
RT_DEVICE Escape lookup(float mu,float r,float y){
 float x=coord(mu,r*r);
 return {cw::direction(mu,r),entry(x,y),entry(x+65.f,y)};
}
RT_DEVICE float channel(Escape v,Escape l,cw::Energy avg,float4 mean,
                       float az,float f,float base){
 f=sat(f);
 // Energy per band reaching the substrate after external reflection.
 float cv=ratio(v.high,f),cl=ratio(l.high,f),ca=ratio(mean,f);
 float dv=cw::budget(v.E,f,cv),dl=cw::budget(l.E,f,cl);
 float rest=dv*dl/fmaxf(1.e-10f,cw::budget(avg,f,ca));
 float ms=(cv*v.E.loss)*(cl*l.E.loss)/fmaxf(1.e-13f,ca*avg.loss);
 // Poisson kernel normalized with respect to dPhi / (2*pi).
 float p=pole(v.azimuth,f)*pole(l.azimuth,f);
 float azimuth=(1-p*p)/(sq(1-p)+2*p*(1-az));
 return ms*azimuth+sat(base)*rest;
}
static __device__ __noinline__ V opaque(V n,V d,V wi,float r,V f,V base,float metal){
 float nv=sat(-dot(n,d)),nl=sat(dot(n,wi));
 if(nv<=0||nl<=0)return 0;
 if(sc.returnMode==1)return cw::wide(nv,nl,r,f,base,metal);
 float y=cw::warp41(r);
 Escape v=lookup(nv,r,y),l=lookup(nl,r,y);
 float cc=(1-nv*nv)*(1-nl*nl);
 // d and wi are both along the path. Forward reflection has az=+1.
 float az=cc>1e-10f?fminf(1,fmaxf(-1,(dot(d,wi)+nv*nl)*rsqrtf(cc))):0;
 float4 mean=entry(130,y);cw::Energy avg=cw::average(r);
 base*=sat(1-metal);
 return {channel(v,l,avg,mean,az,f.x,base.x),channel(v,l,avg,mean,az,f.y,base.y),
         channel(v,l,avg,mean,az,f.z,base.z)};
}
static __device__ __noinline__ float select(float nv,float rough,V f,V base,float metal){
 return cw::proposal(nv,rough,f,base,metal);
}
} // namespace walk48
