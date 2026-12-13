#pragma once
// Include after mat1848/common.cuh. No path state, extra trace or lookup.
// The footage renderer supplies face dye from the deformed CC0 nail bed.
// This is the diffuse, angularly averaged part of a thin keratin slab.
// The existing specular integrator owns the dielectric reflection.
namespace nail49 {
using namespace mat1848;
M48 void coat(mat1848::Surface& s,mat1848::Plane q,float fp){
 float x=q.x-18.125f,y=q.y;
 bool local=fabsf(x)<.010f&&fabsf(y)<.010f;
 if(!local)x=q.x-18.f;
 float fiber=mat1848::grain(x,.124f*y,2310.f,fp,651u);
 float ridges=mat1848::grain(.79f*x+.33f*y,.27f*y,704.f,fp,723u);
 float coarse=mat1848::grain(x,y,315.f,fp,741u);
 s.roughness=.322f+.054f*fiber+.047f*ridges+.034f*coarse;
 s.f0=mat1848::grey(.0425f);s.metallic=0.f;
 s.normal=mat1848::bump(s.normal,q,.017f*fiber+.008f*ridges,.006f*coarse);
 if(!local){
  // Older geometry already has its own dye. A flattened chart has no
  // distal origin, so it must never be interpreted as a nail bed.
  s.albedo=mat1848::clamp3(mat1848::scale(s.albedo,1.f+.017f*fiber+.028f*coarse));return;
 }
 float u=x*(1.f/.006f),v=y*(1.f/.006f);
 float w=mat1848::sq(u);
 float softness=fminf(.22f,.055f+fp*94.f);
 float base=v+.48f*w+.073f*u+.019f*ridges;
 float halfMoon=mat1848::ramp(-.47f+softness,-.47f-softness,base);
 float out=v+.174f*w+.026f*u+.013f*cosf(9.76f*u)+.009f*coarse;
 // A clipped margin, about half a millimetre at the centre.
 float aa=fminf(.10f,.016f+fp*83.f);
 float edge=mat1848::ramp(.901f-aa,.901f+aa,out);
 float fold=mat1848::ramp(.74f,1.f,w+v*v-.26f*w*v*v)*mat1848::ramp(.66f,.27f,v);
 // Absorption coefficients in inverse mm. The two diffuse traversals
 // use the cosine-weighted mean refracted distance at eta 1.51.
 float path=2.284f*(.437f+.041f*ridges+.036f*coarse-.212f*edge);
 auto T=mat1848::rgb(expf(-.218f*path),expf(-.344f*path),expf(-.466f*path));
 auto bed=mat1848::blend(s.albedo,mat1848::rgb(.607f,.244f,.206f),.38f);
 bed=mat1848::blend(bed,mat1848::rgb(.727f,.502f,.418f),.71f*halfMoon);
 // The free portion sees the air gap under the plate. Use the average
 // transmitted flux there, keeping it within the diffuse energy budget.
 bed=mat1848::blend(bed,mat1848::rgb(.826f,.712f,.596f),.77f*edge);
 float rim=mat1848::ramp(.78f-aa,.88f+aa,w+v*v-.26f*w*v*v)
          *mat1848::ramp(-.08f,-.39f,v);
 bed=mat1848::blend(bed,mat1848::rgb(.712f,.424f,.336f),.48f*rim);
 s.roughness+=.082f*rim+.056f*edge;
 auto matrix=mat1848::rgb(.713f,.541f,.437f);
 auto reflected=mat1848::add(matrix,mat1848::mul(T,mat1848::add(bed,mat1848::scale(matrix,-1.f))));
 s.albedo=mat1848::clamp3(mat1848::scale(reflected,1.f-.099f*fold+.017f*fiber+.012f*coarse));
}
}
