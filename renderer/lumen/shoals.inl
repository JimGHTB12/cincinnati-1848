#pragma once
#include "../../modules/river_sim/submerged.cuh"
// Close the transmission path on the first real solid within the euphotic
// layer. Deep rays stay with the finite-volume solution. Fresnel at the
// eye-side boundary is applied by the caller, only once.
__device__ __noinline__ V belowSurface(V p,V n,V d,V sun,V incident,float4 flow,float fp,V deep,bool rut){
 V transmitted=ohio::refractBelow(d,n);
 V towardLight=-V(ohio::refractBelow(-sun,n));
 float mu=sat(-dot(n,transmitted)),ml=sat(dot(n,towardLight));
 V origin=p-n*.000066f;
 float reach=rut?.095f:.92f;
 Hit bed=trace(origin,transmitted,reach);
 if(bed.d>reach||bed.k==32)return deep;
 V q=origin+transmitted*bed.d;
 V g=dot(bed.n,transmitted)<0?bed.n:-bed.n;
 V pigment=rgb(bed.c);
 // Carry clay, stones, hemp and the painted hull through the same spectral
 // material evaluator. Charts in garments do not extend into the river.
 if(fp<.052f){
   auto stuff=md25::sample(bed.k,toWorld(q),toWorld(g),toWorld(-transmitted),pigment,fp,0u);
   pigment=stuff.albedo;
   V mapped=internal(stuff.normal);
   if(dot(mapped,-transmitted)>.01f)g=mapped;
 }
 // Effective underwater absorption by saturated porous substrate. Scattering
 // inside wet mineral grains falls as the refractive contrast diminishes.
 bool grit=bed.k==GROUND||bed.k==STONE||bed.k==DIRT||bed.k==31;
 float height=fmaxf(.0001f,bed.d*mu);
 float tSun=height/fmaxf(.25f,ml);
 // Account for partial shade from an overhanging wheel or a hull. The
 // illumination is measured above this surface; occluders in the water
 // reduce ONLY the bottom return, not the light scattered above them.
 bool shadow=tSun>.001f&&blocked(q+g*.00023f,towardLight,tSun-.00043f);
 float normalGain=(.22f+.78f*sat(dot(g,towardLight)))/(.22f+.78f*ml);
 pigment*=((grit?.61f:.78f)*(1-ohio::fresnel(dot(n,sun)))*normalGain*(shadow?.24f:1.f));
 // The rut has a much higher mineral concentration than the flowing Ohio.
 // Its suspended mass is inferred, bounded by mud at the bottom and wind
 // blown patches at the edge. Dimensions are multiples of river suspension.
 float suspension=rut?mix(6.f,18.f,noise(p*V(5.5,5.5,2))):flow.w;
 float depth=rut?height:fmaxf(height,flow.z);
 auto strata=ohio::column(depth,suspension);
 strata.lower=fmaxf(0.f,height-strata.upper);
 strata.upper=fminf(height,strata.upper);
 float phase=ohio::hg(fminf(1.f,fmaxf(-1.f,dot(towardLight,transmitted))),.87f);
 float3 a=wm26::absorption();
 V returned(
    ohio::underBand(a.x+.035f,.198f,5.45f,mu,ml,phase,strata,pigment.x),
    ohio::underBand(a.y+.075f,.44f,5.27f,mu,ml,phase,strata,pigment.y),
    ohio::underBand(a.z+.188f,1.19f,4.72f,mu,ml,phase,strata,pigment.z));
 V value=incident*returned;
 return rut?value:mix(value,deep,S(.56f,reach,bed.d));
}
struct Basin {V bottom,mirror,weight;bool valid;};
__device__ __noinline__ Basin roadWater(V p,V n,V g,V d,V sun,V dry,float fp,float rough,Sampler rng,U&seed){
 // Evaluate only sheeting water with measurable support, excluding falling
 // drops. The effective film breaks up over grains standing above the bed.
 if(g.z<.38f||p.z<.17f)return {};
 Hit support=trace(p-Z*.00006f,-Z,.085f);
 if(support.k==32||support.d>.084f)return {};
 float film=S(.00039f,.004f,support.d);
 if(film<.001f)return {};
 float nv=sat(dot(n,-d));
 float F=ohio::fresnel(nv);
 V incident=0;
 // Explicitly integrate solar and diffuse irradiance entering the puddle.
 V o=p+g*.00036f;
 V beam=dot(n,sun)>0&&!blocked(o,sun,1200)?sunPower(p):V(0);
 V w=n*sqrtf(1-rng.q(13))+around(n,cosf(tau*rng.q(14)),sinf(tau*rng.q(14)))*sqrtf(rng.q(13));
 if(w.z>0.f&&!blocked(o,w,1300))incident=scatteredSky(p,w);
 incident+=beam*sat(dot(n,sun));
 V bed=belowSurface(p,n,d,sun,incident,{},fp,dry*incident,true);
 // Evaluate the finite solar source. The random draw samples a visible
 // GGX microsurface for all other directions (sky, horse, carriage spokes).
 float glint=shine(n,d,sun,rough,1.f)*ohio::fresnel(sat(dot(unit(sun-d),sun)));
 V L=mix(dry*incident,bed,film)*(1-F)+beam*glint;
 V r=ggxDir(d,n,rough,rng.q(9),rng.q(10));
 float nr=dot(n,r);
 if(nr<.0001f||dot(g,r)<.0001f)return {L,r,0,true};
 float lv=smithLambda(nv,sq(sq(rough))),ll=smithLambda(nr,sq(sq(rough)));
 float weight=ohio::fresnel(sat(dot(unit(r-d),-d)))*(1+lv)/(1+lv+ll);
 return {L,r,V(weight),true};
}
