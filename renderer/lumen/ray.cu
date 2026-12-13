#include "common.h"
#include <optix_device.h>
extern "C" __constant__ Scene sc;
#define RT_DEVICE __device__ __forceinline__
#include "rest.inl"
#include "geometry.inl"
#include "../../modules/granular_ground/limestone.cuh"
#include "clock.inl"
extern "C" __global__ void __closesthit__hit(){
 U placement=optixGetInstanceId(),inst=placementSlot23(placement),face=optixGetPrimitiveIndex();
 optixSetPayload_9(variation23(placement));
 Tri t=sc.data[inst][face];V deformed=0;
 if(sc.motion&&sc.motion[inst].count>1){
    auto hit=deform(sc.data[inst],sc.motion+inst,face,optixGetTriangleBarycentrics());
    t=hit.face;deformed=hit.smooth;
 }
 if((int)inst==sc.sprayID&&t.kind==32)t.kind=39+min(2u,((t.color>>8)&255u)-53u);
 sampleRest(t);
 gg35::limestone(t);
 V ng=cross(t.b-t.a,t.c-t.a);
 optixSetPayload_8(encodeUnit(optixTransformNormalFromObjectToWorldSpace(ng)));
 if(dot(deformed,deformed)>.1f)ng=deformed;
 V *norm=sc.normals[inst];
 if(norm){float2 st=optixGetTriangleBarycentrics();V *v=norm+3*optixGetPrimitiveIndex();V smooth=v[0]*(1-st.x-st.y)+v[1]*st.x+v[2]*st.y;if(dot(smooth,smooth)>.1)ng=smooth;}
 V n=unit(optixTransformNormalFromObjectToWorldSpace(ng));
 optixSetPayload_0(__float_as_uint(optixGetRayTmax()));optixSetPayload_1(t.color|((t.kind|(inst==sc.yawlID?128:0))<<24));
 optixSetPayload_2(__float_as_uint(n.x));optixSetPayload_3(__float_as_uint(n.y));optixSetPayload_4(__float_as_uint(n.z));
}
extern "C" __global__ void __miss__air(){optixSetPayload_0(0);}
struct Hit{float d;U c,k;V n;bool yawl;float u,v;U axis;V ng;U variation;};
RT_DEVICE Hit trace(V o,V d,float maxD=6000,bool any=false,float tmin=.00018f){
 U a=1,b=0,c=0,e=0,f=0,u=0,v=0,axis=0,face=0,variation=0;
 optixTrace(sc.world,o,d,tmin,maxD,shutterTime(),255,any?OPTIX_RAY_FLAG_TERMINATE_ON_FIRST_HIT|OPTIX_RAY_FLAG_DISABLE_CLOSESTHIT:0,0,1,0,a,b,c,e,f,u,v,axis,face,variation);
 return {a?__uint_as_float(a):1e6f,b&0xffffff,(b>>24)&127u,{__uint_as_float(c),__uint_as_float(e),__uint_as_float(f)},bool(b>>31),__uint_as_float(u),__uint_as_float(v),axis,decodeUnit(face),variation};
}
RT_DEVICE bool blocked(V o,V d,float r=350,float tmin=.00019f){
 U a=1,b=0,c=0,e=0,f=0;
 optixTrace(sc.world,o,d,tmin,r,shutterTime(),255,OPTIX_RAY_FLAG_TERMINATE_ON_FIRST_HIT|OPTIX_RAY_FLAG_DISABLE_CLOSESTHIT|OPTIX_RAY_FLAG_DISABLE_ANYHIT,0,1,0,a,b,c,e,f);return a!=0;
}
RT_DEVICE V toWorld(V a){return {a.x,a.z,-a.y};}
RT_DEVICE V internal(V a){return {a.x,-a.z,a.y};}
#include "surface.inl"
#include "eye.inl"
RT_DEVICE V sky(V d,bool disc=false){
 float z=fmaxf(0,d.z),mu=dot(sc.sun,d);
 V base=mix(V(.633,.711,.796),V(.115,.271,.53),powf(z,.483f));
 base+=V(1,.889,.728)*(.055/(1.08-mu));
 if(z>.008){
 V pt=d*(1/(d.z+.006))*2.6f;pt.x-=sc.time*.008;
 float f=fb(pt+noise(pt*2.17)*.29);
 float c=S(.489,.718,f)*S(.013,.165,z);
 base=mix(base,V(1.3,1.274,1.224)*(.72+.46*noise(pt*2+sc.sun*.36)),c*.9);
 }
 if(disc&&mu>.999989)base+=V(52,44,32);
 return base;
}
RT_DEVICE V air(V c,V o,V d,float r){
 float h=fmaxf(0,o.z+.5*d.z*r);
 float fog=1-expf(-r*(.28+.72*S(4,180,r))*(.00034+.00051*expf(-h*.044)));
 return mix(c,V(.64,.697,.732)+V(.24,.203,.168)*powf(sat(dot(d,sc.sun)),4),fog);
}
RT_DEVICE float rand1(U&seed){return rnd(seed+=0x9e3779b9u);}
RT_DEVICE V around(V n,float x,float y){
 V u=unit(cross(n,fabs(n.z)>.95f?X:Z));return u*x+cross(n,u)*y;
}
RT_DEVICE V cosineDir(V n,U&seed){
 float a=rand1(seed)*tau,b=rand1(seed);return n*sqrtf(1-b)+around(n,cosf(a),sinf(a))*sqrtf(b);
}
RT_DEVICE V reflect(V d,V n){return d-n*(2*dot(d,n));}
RT_DEVICE float pow5(float x){return x*x*x*x*x;}
#include "ggx.inl"
#include "transport.inl"
RT_DEVICE V wave(V p,float dist){
 float4 a=tex2D<float4>(sc.wave[0],p.x/128,p.y/128),b=tex2D<float4>(sc.wave[1],p.x/24,p.y/24),c=tex2D<float4>(sc.wave[2],p.x/4,p.y/4);
 float f=.43+.77*noise(V((p.x+.61*sc.time)*.21,p.y*.21,11)+V(a.w*2));
 float l=1-.71*S(40,237,dist);
 V w=V(a.x,a.y,a.z)+(V(b.x,b.y,b.z)+V(c.x,c.y,c.z)*l)*f;
 return w;
}
RT_DEVICE V river(V o,V d,float &r,V sun,U&seed,float pixel,float4 sample,Sampler rng){
 V n; if(!sc.river){
 V p=o+d*r;
 // bracket the first crossing along grazing sightlines
 float zmin=fmaxf(.01f,(.185f-o.z)/d.z),zmax=(-.185f-o.z)/d.z;
 float lo=zmin,hi=zmax;
 for(int i=1;i<=12;i++){float q=mix(zmin,zmax,i/12.f);V pt=o+d*q;if(pt.z<wave(pt,q).x){hi=q;break;}lo=q;}
 for(int i=0;i<7;i++){float q=(lo+hi)*.5;V pt=o+d*q;if(pt.z<wave(pt,q).x)hi=q;else lo=q;}
 r=(lo+hi)*.5;p=o+d*r;V w=wave(p,r);
 n=unit(V(-w.y,-w.z,1));
 }else{
 float4 u=sc.restoreSlopes?make_float4(rng.q(15),rng.q(16),rng.q(17),rng.q(18)):float4{};
 auto path=crestPath(o+d*r,d,sample,sun,pixel,pixel*r,seed,true,6000,u);
 if(path.weight==0)return path.add;
 V ignore1,ignore2;
 V incident=path.end.d<6000?integrate(path.end,path.o,path.d,sun,seed,pixel,true,ignore1,ignore2,rng):environment(path.o,path.d);
 return path.add+atmospheric(incident,path.o,path.d,path.end.d,seed)*path.weight;
 }
 V p=o+d*r;
 V ray=reflect(d,n);float cosI=sat(-dot(d,n));
 float fr=ohio::fresnel(cosI);
 Hit b=trace(p,ray);
 V ignore1,ignore2;V refl=b.d<6000?integrate(b,p,ray,sun,seed,pixel,true,ignore1,ignore2,rng):environment(p,ray);
 refl=atmospheric(refl,p,ray,b.d,seed);
 V sunlit;float foam=sc.river?sat(sample.w):0;
 V scattered=rippleScatter(p,n,d,sun,cosI,foam,sunlit,seed,false);
 V specular=sunlit*unfilteredEnergy(p,r*pixel,cosI,dot(ray,sc.sun))*fr;
 return scattered+(refl*fr+specular)*(1-foam);
}
#include "mist.inl"
extern "C" __global__ void __raygen__film(){
 auto id=optixGetLaunchIndex();
 U work=id.x+id.y*optixGetLaunchDimensions().x;
 if(work>=sc.taskCount)return;
 U idx=sc.indices?sc.indices[work]:work;
 id.x=idx%sc.w;id.y=idx/sc.w;
 float sumSq=0,rangeMin=1.e6f,rangeMax=0;
 bool mixed=false;U last=0;
 V sum=0;Guide g={};int coverage=0;
 for(int j=0;j<sc.spp;j++){
 int i=sc.offset+j;
 U pxhash=hash32(idx)^sc.key;
 Sampler rng={U(i),pxhash};
 U seed=pxhash^hash32(i+174);
 float t=rng.q(4);
 if(sc.clockSlots)sc.clockSlots[work]=sc.shutterStart+sc.shutterScale*t;
 Gaze view=viewray(rng,id.x,id.y,t);
 V o=view.o,d=view.d;float pix=view.footprint;
 float a=tau*rng.q(6);
 V sun=unit(sc.sun+around(sc.sun,cosf(a),sinf(a))*(.00465f*sqrtf(rng.q(7))));
 Hit h=trace(o,d);
 V glass=1;
 if(h.k==GLASS&&opticalFront(h,o+d*h.d)){
   // Walk a true reflected ray from the uncoated crown all the way to the
   // river, over the same atmosphere and full height-field as a direct view.
   V p=o+d*h.d,n=dot(h.n,d)<0?h.n:-h.n;
   glass=uncoated(n,d);
   o=p+n*.00028f;d=reflect(d,n);h=trace(o,d);
 }
 V mist=0;bool atomized=false;
 #pragma unroll 1
 for(int e=0;e<6&&airborne(h);e++){
    atomized=true;
    if(!crossingDrop(h,o,d,sun,pix,seed,glass,mist))break;
 }
 float r=d.z<-.00001f?-o.z/d.z:1e7f;
 V c,primary=0,tint=0,guide=0;bool solid=false;
 float4 sample={};
 bool wet=false;
 if(atomized&&sc.river&&o.z<.145f){
   auto w=waveCrossing(o,d,h.d,pix,.0006f);
   if(w.s>0){wet=true;r=w.s;sample=w.water;}
 }else wet=sc.river?(r<h.d+6&&ohio::intersect(sc.river,toWorld(o),toWorld(d),sc.time,pix,r,sample)):(r<4000&&o.y+d.y*r<1.8);
 if(wet&&r<h.d)c=river(o,d,r,sun,seed,pix,sample,rng);
 else if(h.d<6000){r=h.d;solid=true;c=integrate(h,o,d,sun,seed,pix,false,primary,tint,rng,&guide);}
 else {c=environment(o,d);r=1e6;}
 V transmission=1;
 if(sc.atmo){
 float3 tr;
 V glow=atm1848::transport(sc.atmo,toWorld(o),toWorld(d),r,rand1(seed),tr);
 transmission=tr;V base=c;c=glow+base*transmission;
 primary=glow+primary*transmission;
 }else{c=atmospheric(c,o,d,r,seed);primary=atmospheric(primary,o,d,r,seed);}
 if(solid&&sc.filter&&!atomized){
 V indirect=(c-primary)*glass;
 float sampleL=dot(indirect,V(.22,.69,.09));
 g.light+=indirect;g.normal+=guide;
 g.noise+=sampleL*sampleL;g.tint+=tint;g.z+=r;coverage++;
 }
 sum+=mist+c*glass;
 if(sc.pilot){
    sumSq+=sq(dot(mist+c*glass,V(.22,.69,.09)));
    U kind=solid?h.k+2u:wet?1u:0u;
    if(j>0&&kind!=last)mixed=true;
    last=kind;
    rangeMin=fminf(r,rangeMin);rangeMax=fmaxf(r,rangeMax);
 }
 }
 sc.out[idx]=sum/sc.spp;
 if(sc.filter){
 float inv=1.f/sc.spp;
 g.light*=inv;g.tint*=inv;g.normal*=inv;g.z*=inv;
 g.noise=(g.noise*inv-sq(dot(g.light,V(.22,.69,.09))))*inv;
 if(coverage!=sc.spp)g.z=0;
 sc.filter[idx]=g;
 }
 if(sc.pilot){
   float y=dot(sum/sc.spp,V(.22,.69,.09));
   float var=fmaxf(0,(sumSq-sc.spp*y*y)/(sc.spp-1.f));
   float residual=coverage==sc.spp&&g.z>0&&dot(g.normal,g.normal)>.85f?fmaxf(0,g.noise*sc.spp):0;
   bool edge=mixed||(rangeMax-rangeMin)>.037f*rangeMin;
   sc.pilot[idx]={y,var,residual,edge?1.f:0.f};
 }
}
