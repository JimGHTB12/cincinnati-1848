#pragma once
// Optional Lumen material patch for the animated, welded H1 eye.
// The primary ray and secondary specular paths retain the native
// atmosphere, camera, solid angle, sun sampling and shutter time.
namespace eye49 {
RT_DEVICE bool optical(const Hit& h){
 return h.k==SKIN&&h.axis&&fabsf(h.u-14.f)<.099f;
}
RT_DEVICE float ring(float x){return expf(-x*x);}
RT_DEVICE V stroma(V dye,float x,float y,float footprint){
 float radius=sqrtf(x*x+y*y);
 float angle=atan2f(y,x);
 float r=radius;
 float3 ridge=mat1848::rgb(cosf(angle),sinf(angle),r);
 float band=mat1848::grain(ridge.x+.021f*r,ridge.y-.012f*r,67.f,footprint*.212f,479u);
 float detail=mat1848::grain(ridge.x-.031f*r,ridge.y,121.f,footprint*.216f,571u);
 float collar=ring((r-2.93f-.33f*band)/.47f);
 V light=mix(dye,V(.089f,.077f,.039f),.46f*collar);
 float fall=.38f+.62f*S(5.96f,5.36f,r);
 float width=fminf(.43f,.056f+footprint*431.f);
 V pupil(.0011f,.00078f,.00061f);
 return mix(pupil,light*(fall*(1+.68f*band+.41f*detail)),S(1.56f-width,1.56f+width,r));
}
// Only the first optical interface gets a transmitted segment. It stops
// at the recessed iris or at the wet inner lid. Never change the seed
// used by the full-scene continuation and finite-disk MIS estimator.
static __device__ __noinline__ void layer(Hit h,V p,V d,V n,float fp,
                                         V& albedo,V& f0,float& rough){
 bool tear=h.u>14.055f&&h.u<14.095f;
 float x=(14.f-h.u)*1000.f,y=h.v*1000.f;
 float rho=x*x+y*y;
 if(!tear&&rho>5.97f*5.97f){
  float fade=S(5.91f,6.71f,sqrtf(rho));
  f0=V(.021f);rough=.082f;
  if(fabsf(h.u-14.f)<.02f)albedo*=.53f+.47f*fade;
  return;
 }
 float eta=tear?1.f/1.333f:1.f/1.376f;
 float mu=sat(-dot(n,d));
 V dir=unit(d*eta+n*(eta*mu-sqrtf(1-sq(eta)*(1-mu*mu))));
 Hit inner=trace(p+dir*.000036f,dir,tear?.00226f:.00675f,false,.000018f);
 if(tear){
  rough=.027f;f0=V(.02037f);
  if(inner.k==SKIN)albedo=mix(albedo,rgb(inner.c),.86f);
  return;
 }
 // Legacy U14 geometry retains its own diffuse iris fallback.
 rough=.015f;f0=V(sq(.376f/2.376f));
 if(inner.k==SKIN&&fabsf(inner.u-14.04f)<.00651f&&inner.d<.00675f)
  albedo=stroma(rgb(inner.c),(14.04f-inner.u)*1000.f,inner.v*1000.f,fp);
}
}
