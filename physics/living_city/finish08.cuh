#pragma once
// Include after mat1848/materials.cuh and modules/uncanny_life/day.inl.
// The moving frame comes from interpolated rest coordinates at the hit.
// No dependence on screen location, actor index or world-space noise.
namespace coach08 {
using namespace mat1848;
M48 bool brass(int k,float u){
 return k==12 && u>19.5f && u<20.5f;
}
M48 bool varnish(int k,float u){
 return k==25 && u>=32.f && u<56.f;
}
// Preserve the scalar incident visibility from the primary geometry solve.
// A charted fitting replaces the generic metal patina in its entirety.
M48 void finish(int k,Surface& s,Plane q,float3 normal,float3 base,float footprint,float seconds){
 if(brass(k,q.x)){
  const float ao=s.ao;
  s=plain(normal,base);s.ao=ao;
  float3 t=q.u;
  life28::shade(k,s,q,footprint,true,t,seconds);
  return;
 }
 if(!varnish(k,q.x))return;
 // Shells, wheels and long frame pieces have independent material axes.
 // The brushed varnish follows the long direction of each bent section.
 const bool wheel=q.x<40.f,body=q.x>=40.f&&q.x<48.f;
 const float u=q.x-(wheel?32.f:body?40.f:48.f),v=q.y;
 const float f=fmaxf(footprint,.000008f);
 const float broad=grain(u,v,7.3f,f,8011u);
 const float grainDrift=grain(.54f*u,.83f*v,15.5f,f,8021u);
 const float along=v+.0027f*grainDrift+.00047f*broad;
 const float lath=fibers(u,along,3.9f,68.f,f,8039u);
 const float pores=fibers(u,along,29.f,441.f,f,8053u);
 const float ridges=fibers(u+.033f*along,along,18.f,914.f,f,8069u);
 // Cracks start on a weathered patch and run with the underlying wood.
 const float check=fibers(u,along,11.f,202.f,f,8081u);
 const float chip=grain(u+.14f*along,v,73.f,f,8087u);
 const float worn=ramp(.025f,.479f,grainDrift*.6f+broad*.72f+chip*.47f);
 const float fissure=worn*ramp(.176f,.429f,check+.29f*pores+.32f*chip);
 const float knock=worn*ramp(.21f,.44f,chip+.51f*lath);
 const float mass=mat1848::sat(.63f*fissure+.85f*knock+.065f*worn);
 const float exposed=mass*(body?.49f:wheel?.96f:.82f);
 const float polish=grain(.87f*u,v,29.f,f,8093u);
 const float scuff=grain(u+.37f*v,.3f*v,411.f,f,8101u);
 // The varnish remains a dielectric above either paint or exposed wood.
 // Fine features lose contrast below the pixel footprint. Unresolved
 // surface slopes remain in the GGX width instead of blinking on and off.
 const float fine=1.f-resolved(f,.0011f);
 const float rough=body?.247f:wheel?.372f:.319f;
 s.normal=bump(normal,q,.016f*chip+.023f*scuff+.009f*broad,
               .019f*lath+.044f*pores+.023f*ridges+.127f*fissure);
 s.roughness=fminf(.736f,fmaxf(.181f,rough+.074f*worn-.072f*polish+
                  exposed*.206f+.046f*check+.029f*scuff+.023f*fine));
 const float shade=1.f+.075f*broad+.068f*grainDrift+.106f*lath+.066f*pores-.264f*fissure;
 const float3 resin=scale(base,shade);
 const float3 bare=scale(mat1848::rgb(.174f,.088f,.041f),.91f+.222f*pores+.218f*lath);
 s.albedo=clamp3(blend(resin,bare,exposed));
 s.metallic=0.f;s.f0=grey(.043f-.012f*exposed);
}
}
