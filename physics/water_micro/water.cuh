#pragma once
#include "micro.cuh"
#include "contact.cuh"
#include "strandline.cuh"
#include "../river_sim/river.cuh"
#define W26D __device__ __forceinline__
namespace wm26 {
// Input q is the final ohio::intersect result, unchanged throughout root finding.
// No second hull or paddle lip. Only the micro-slope is used for radiance.
struct Surface {float3 normal;float foam,film;};
W26D Surface refine(const float4* grid,float3 p,float4 q,float4 flow,float t,float fp){
 if(fp>.045f)return {ohio::normal(q),q.w,0};
 float4 edge=ohio::hullBand(grid,p.x,p.z);
 Tracer a=tracer(p.x,p.z,t,flow.x,flow.y,edge.x,q.w,fp);
 Wave delta=capillaries(p.x,p.z,t,fp,a.film,.68f+.32f*ramp(0,.6f,flow.z));
 q.y+=delta.dx; q.z+=delta.dz;
 return {ohio::normal(q),a.foam,a.film};
}
// Keep #03 two-layer mass/phase closure, replace broad-band absorption
// with measured water plus inferred dissolved color and suspended minerals.
W26D float3 body(float4 flow,float cosi,float sunCos,float3 incident){
 float c=clip(cosi),mu=sqrtf(1-(1-c*c)/sqr(1.333f));
 float phase=ohio::hg(fminf(1.f,fmaxf(-1.f,-(sunCos-.663665f*c)/1.776889f-.8278f*mu)),.87f);
 ohio::Strata s=ohio::column(flow.z,flow.w);
 float3 a=absorption();
 return {incident.x*ohio::layer(a.x+.035f,.198f,5.45f,mu,phase,s,.261f),
 incident.y*ohio::layer(a.y+.075f,.44f,5.27f,mu,phase,s,.205f),
 incident.z*ohio::layer(a.z+.188f,1.19f,4.72f,mu,phase,s,.111f)};
}
// Short post-impact runoff bends the *coat* normal, preserving dry relief.
W26D float3 coatNormal(float3 dry,float3 geo,Coat w,float u,float v,float fp){
 if(w.saturation<=0||fp>.012f)return dry;
 float side=grain(u*121.f+grain(u*31.f,v*28.f,9)*.49f,v*9.f,171)-.5f;
 float drop=grain(u*347.f,v*269.f,97)-.5f;
 float detail=ramp(.006f,.0006f,fp);
 float k=detail*(.21f*w.film+.32f*w.drip);
 float3 n=blend3(dry,geo,.29f*w.film);
 n.x+=geo.z*k*(side+.45f*drop); n.z-=geo.x*k*(side+.45f*drop);
 n.y+=k*.42f*drop;
 return norm(n);
}
W26D bool porous(int k){return k==3||k==4||k==18||k==36||k==8||k==2||k==19;}
// Call once after evaluating the dry base. rest = world XYZ for static
// objects, (bow distance, up height, port distance) for the filming yawl.
// high water only attaches to static hulls. relief positive toward the light side.
W26D Coat wet(const float4* grid,float3 p,float3 rest,float3 ng,int k,
 float t,float fp,float3& base,float& rough,float3& f0,
 bool yawl=false,float relief=0,float cavity=0,float splash=0){
 if(!grid||p.y<-.4f||p.y>(yawl?.92f:.65f))return {};
#if !defined(WM26_LEGACY_RIVER)
 // RIVER-72 publishes the query without a feature macro.
 // Define WM26_LEGACY_RIVER only for archived pre-72 solver headers.
 if(!yawl&&bankMaterial(k)&&p.x>552.f&&p.x<584.f&&p.z>357.f&&p.z<373.f){
 float4 sample=ohio::runup(grid,p.x,p.z);
 if(sample.w>=0){
 Coat w=residue(p,ng,k,{sample.x,sample.y,sample.z,sample.w},fp,relief,cavity);
 bankFinish(w,k,base,rough,f0);
 return w;
 }
 }
#endif
 if(!porous(k)&&k!=5)return {};
 float4 kbank=ohio::bank(grid,p.x);
 if(p.z<kbank.x-.34f||p.z>kbank.y+.34f)return {};
 float4 h=ohio::surface(grid,p.x,p.z,t,fp);
 float high=yawl?h.x:fmaxf(h.x,ohio::hullBand(grid,p.x,p.z).w);
 float u=rest.x+.731f*rest.z;
 bool stone=k==8||k==2||k==19;
 float porosity=k==36?.93f:(stone?.34f:(k==4?.22f:.65f));
 float pocket=clip(cavity-relief*87);
 if(yawl&&rest.y>.37f){
 // Sparse old wet hand or line marks on a worn gunwale. The bow
 // spray itself does not clear the rail in this shot.
 float rail=.494f+.078f*sqr(rest.x/2.71f)+(rest.x>0?.21f:.1071f)*sqr(sqr(rest.x/2.71f));
 float mark=ramp(.71f,.94f,grain(6*rest.x,17*rest.z,73)+.19f*grain(61*rest.x,49*rest.z,14));
 splash=clip(splash+mark*ramp(.113f,.025f,fabsf(rest.y-rail))*.64f);
 }
 Coat w=stain(u,rest.y,p.y+relief*ng.y,h.x,high,fp,porosity,pocket,splash);
 if(yawl){
 auto rinse=runoff(rest,t,fp);
 w.film=clip(w.film+rinse.cover+.67f*rinse.bead);
 w.drip=clip(w.drip+.53f*rinse.cover+rinse.bead);
 w.saturation=clip(w.saturation+rinse.cover);
 base=scaled(base,1-.16f*rinse.cover);
 }
 if(k==5){
 // No pore climb on wrought iron. Only films and retained rivulets.
 float contact=ramp(.059f+fp,.003f-fp,p.y-high);
 w.saturation=clip(contact+w.drip*.75f+splash);
 w.film=w.saturation;w.climb=0;w.algae*=.24f;w.mineral*=.49f;
 base=scaled(base,1-.29f*w.film);
 rough=lerp1(rough,.103f,w.film);f0=blend3(f0,fresnel(1),w.film);
 return w;
 }
 if(!yawl&&k==3&&fabsf(p.x-29.5f)<4.17f&&fabsf(fabsf(p.z-12)-5.88f)<1.21f){
 // Float ends are exposed cross-grain. A wetter pore network
 // holds beads well above the film that runs off longitudinal faces.
 float end=ramp(.46f,.94f,fabsf(ng.z));
 float cap=end*ramp(.29f,.037f,p.y-high);
 float patch=grain(p.x*26,p.y*13,131)+.36f*grain(p.x*115,p.y*91,715);
 w.saturation=clip(w.saturation+.65f*cap);
 w.film=clip(w.film+cap*ramp(.33f,.88f,patch));
 w.drip=clip(w.drip+cap*.36f*patch);
 }
 apply(w,base,rough,f0);
 return w;
}
} // wm26
#undef W26D
