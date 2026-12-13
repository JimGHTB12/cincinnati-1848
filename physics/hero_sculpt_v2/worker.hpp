#pragma once
#include "skin.hpp"
namespace sculpt31 {
// Human's local x runs along the held line. Map the millimetre cage from
// proximal +X, dorsal +Y and radial +Z into the two mirrored wrist frames.
inline void draw(Mesh& m,int id,int s,C skinRGB,double t,double q,double hold,double point){
 hand::Sculpt sculpt;
 sculpt.palm(0);
 double release=1-sat((hold-.088)/.912);
 double wire=id==29?12.:13.;
 if(id==29&&s<0)release=.83;
 for(int k=0;k<4;k++){
  double f=1.-smooth((release-.058*k)/.826);
  if(!k)f*=1.-point;
  double twist=sin(t*2.4+q+.72*k);
  double length=array<double,4>{72.,76.,70.,59.}[k];
  double radius=8.96-.49*k;
  double z=4-20.1*k;
  double R=wire+radius-.7;
  double bend=.26+.086*k+.023*twist;
  double angle=(1-f)*bend+f*(length/R);
  // Integrate the distal arc in the sagittal plane, keeping material
  // distances fixed while opening the fingers in succession.
  array<V,6> p;
  for(int j=0;j<6;j++){
   double u=1-j*.2,a=angle*u,b=length/angle;
   double lateral=(1-f)*u*(1.39-k)*5.3;
   p[j]={64-b*sin(a),-42+R+(1-f)*12-b*(1-cos(a)),z+lateral+.76*cos(3*u+k)};
  }
  sculpt.digit(k,p,radius,true);
 }
 double r=smooth(release*1.23);
 sculpt.digit(4,{V{88-30*r,-63+19*r-14*sin(pi*r),-12+66*r},V{94-25*r,-58+21*r-12*sin(pi*r),5+46*r},
               V{99-18*r,-46+17*r-7*sin(pi*r),20+28*r},V{102-10*r,-31+9*r,31+11*r},
               V{103-4*r,-18+3*r,33+1*r},V{104,-15,25}},10.6,true);
 sculpt.refine(false);
 V dye{double(skinRGB>>16),double((skinRGB>>8)&255),double(skinRGB&255)};
 skin(m,sculpt,dye,s>0,[&](int,V p,V& hue){
  double u=p.x-64,v=p.y+42;
  double d=hypot(u,v),margin=(wire+.22)*smooth((.48-release)/.27)*smooth((32-p.z)/11);
  if(d<margin+1.6){
   double a=margin-d;
   double press=a>.6?a:a<-.6?0:(a+.6)*(a+.6)/2.4;
   p=p+V{u,v,0}*(press/max(1.e-6,d));
   hue=hue+V{10,14,11}*sat(press/.7);
  }
  double heel=smooth((p.x-121)/76);
  // The short wrist terminates beneath the forearm skin.
  return V{p.z+26,162-p.x+29*smooth((p.x-162)/65),s*(p.y+14+12*heel)};
 },true);
}
}
