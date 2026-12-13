#pragma once
#include <cmath>
namespace living_fibres {
// Thread intervals and nap height in metres. Colour is the area-average
// response over the material patch, not a world-space noise lookup.
enum Cloth { worsted, flax, plain_wool };
struct Sample {double tone,height;};
inline double attenuation(double fp,double pitch){
 double a=fp/pitch;
 return a>1.7?0.:exp(-2.47*a*a);
}
inline Sample yarn(Cloth type,double x,double y,double dx,double dy,double seed){
 constexpr double twopi=6.283185307179586;
 double a=type==flax?.00067:(type==worsted?.00048:.00084),b=a*1.134;
 double u=x/a+.094*sin(137*y+seed),v=y/b+.13*cos(88*x-seed);
 double fu=attenuation(dx,a),fv=attenuation(dy,b);
 double warp=fu*cos(twopi*u),weft=fv*cos(twopi*v);
 double twill=type==worsted?sin(twopi*(u+v)/4):cos(twopi*u*.5)*cos(twopi*v*.5);
 double fibre=.5*(warp+weft)+.5*(warp-weft)*twill;
 double slub=.024*sin(x*232+seed+.86*cos(y*41))+.022*cos(y*127-seed+.33*sin(x*26));
 double nap=type==flax?.000064:.000129;
 return {1+.125*fibre+slub+.018*cos(x*47+1.4*sin(y*15)+seed),nap*fibre};
}
}
