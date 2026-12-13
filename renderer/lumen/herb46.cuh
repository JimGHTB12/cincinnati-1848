#pragma once
// Apply at IAS assembly. The three translation components and the placement
// ID are left bit-identical to rest, including signed zeros. OptiX applies
// the inverse transpose of the sheared basis to the interpolated normal.
#include <cmath>
namespace herb46 {
template<class Instance> inline void bend(Instance& a,float time,int family){
 auto m=a.transform;
 const float x=m[3],y=m[11],z=-m[7];
 const float w=2.011111f-x,h=y-17.05f;
 // Wind v7.6 at the plant crown, with a short response lag. North is -Z.
 float t=time-(family==1?.13f:.22f);
 float along=.85f*powf(fmaxf(2.f,y+.27f)*.1f,.16f)
    +.21f*sinf(.72f*t+.12f*w+22.015625f)+.135f*sinf(1.39f*t+.38f*h);
 float cross=-.21f*sinf(.84f*t-.14f*h+11.0078125f);
 float wake=sinf(.91f*x+.531f*z-2.02f*t);
 float flutter=sinf(3.21f*x+1.88f*z-4.37f*t+.39f*wake);
 float flex=family==1?.049f:.031f;
 float sx=flex*(cross*along+.076f*flutter);
 float sz=flex*(along*along-.44f+.145f*wake+.052f*flutter);
 // Left multiplication by I + (sx,0,sz) ⊗ Y in world XYZ. The renderer
 // stores (X,-Z,Y). det=1 and displacement is zero anywhere at root height.
 for(int j=0;j<3;j++){
    m[j]+=sx*m[8+j];
    m[4+j]-=sz*m[8+j];
 }
}
}
