#pragma once
#include "mesh.hpp"
namespace flight {
// World-space trajectory with continuous position and velocity. The gull
// glides low past the yawl, banks into the current and climbs in clear air.
struct Key{double t;V p,v;};
V centre(double t){
 constexpr Key path[]={
   {-1,{26,7.6,95},{6.4,.33,-6.1}},
   {4,{54,8.1,69},{6.23,-.72,-3.16}},
   {8,{76.82,2.66,54.56},{5.14,-1.09,-7.18}},
   {9.37,{81.89,1.21,43.74},{1.81,-.124,-8.71}},
   {11.57,{74.5,3.193,30.94},{-7.97,1.21,-1.03}},
   {15.81,{39.84,8.26,36.48},{-7.92,1.46,3.81}},
   {22,{-.177,13.74,67.41},{-7.31,-.78,5.1}},
   {29.74,{-59.19,8.02,89},{-7.76,.99,-1.31}},
   {36.49,{-100.71,15.77,61.2},{-3.07,.847,-7.73}},
   {44,{-145.35,19.43,49.48},{-7.49,-.93,4.45}},
   {52,{-186.01,9.43,88.2},{-7.52,.13,4.11}},
   {61,{-253.37,14.2,95.4},{-7.71,.58,-5.92}}};
 int i=0;
 while(i<int(size(path))-2&&path[i+1].t<t)i++;
 Key a=path[i],b=path[i+1];
 double dt=b.t-a.t,v=(t-a.t)/dt;
 return mix(a.p,b.p,smooth(v))+(a.v*(1-v)-b.v*v)*(dt*v*(1-v));
}
template<class F>void plume(Mesh&m,F shaft,double width,C pigment,V axis,int steps){
 // The paired webs taper independently along the shaft; asymmetry and
 // curvature keep the primaries overlapped against the neighboring remiges.
 auto vane=[&](double u,double v){
  V a=shaft(v),d=(shaft(sat(v+.003))-shaft(sat(v-.003))).unit();
  V across=(axis-d*d.dot(axis)).unit();
  return a+across*((u-.414)*width*sqrt(.027+sin(pi*(.143+.857*v))))-Y*(.006*pow(2*u-1,2));
 };
 m.surface(3,steps,pigment,22,vane,false);
}
void glide(Mesh&m,double t){
 V p=centre(t);
 V vel=(centre(t+.008)-centre(t-.008))*(1./.016);
 V lat=vel.cross(Y).unit(),acc=(centre(t+.05)+centre(t-.05)-p*2.)*400;
 double bank=clamp(atan2(acc.dot(lat),9.81+acc.y),-.844,.844);
 double yaw0=atan2(vel.z,vel.x);
 double rise=atan2(vel.y,hypot(vel.x,vel.z));
 double beat=t*19.61+.583*sin(2.61*t+.93);
 double active=smooth(1.63*(sin(2.19*t+.52)+.437))*(1.-gestures::cue(t,7.81,9.14,.55,.16));
 double dip=.015*active*sin(beat-.29);
 auto placed=m.local(yaw(yaw0,p-Y*dip)*pitch(rise+.023+dip)*
                    Basis{{},X,{0,cos(bank),sin(bank)},{0,-sin(bank),cos(bank)}});
 constexpr C snow=0xdcdcd3,slate=0x91999e,ink=0x292c30;
 {
  auto forward=m.local(pitch(-pi*.5));
  m.loft({{-.229,.026,.041},{-.183,.046,.054},{-.091,.068,.065},
   {.014,.075,.073},{.088,.067,.056},{.136,.049,.043},{.17,.039,.034}},snow,22,22);
 }
 m.oval({-.037,.032,0},{.172,.046,.065},0xa2acb2,22,20,8);
 {
  auto head=m.local(pitch(-rise*.53,{.154,.022,0})*yaw(.134*sin(.978*t)));
  m.oval({},{.071,.057,.052},snow,22,24,12);
  m.rod({.049,-.006,0},{.119,-.008,0},.016,0xc4984a,0,9,.01);
  m.rod({.118,-.008,0},{.133,-.015,0},.01,0xbd9148,0,8,.003);
  for(int s:{-1,1}){
   m.oval({.033,.007,.046*s},{.006,.006,.004},ink,6,10,6);
   m.oval({.096,-.015,.009*s},{.007,.004,.002},0x863c21,0,8,4);
  }
 }
 for(int j=-6;j<=6;j++){
  double s=j/6.;
  plume(m,[&](double v){
   return V{-.134-.181*v*(1-.205*abs(s)),.01-.021*v+.024*v*v*sin(bank)*s,
            s*(.039+.081*v*(1.+.18*active))};
  },.03,tint(snow,.919+.079*rand01(j)),Z,6);
 }
 for(int s:{-1,1}){
  double flap=.133+.533*active*sin(beat);
  double wrist=flap-.224+.424*active*sin(beat-.92);
  double tip=wrist-.117-.261*active*cos(beat-1.12);
  V shoulder={.041,.029,.047*s};
  V elbow=shoulder+V{-.064,.188*sin(flap),s*.188*cos(flap)};
  V carpus=elbow+V{.104,.187*sin(wrist),s*.187*cos(wrist)};
  V end=carpus+V{-.232-.042*active,.304*sin(tip),s*.304*cos(tip)};
  auto leading=[&](double v){
   array<V,4> nodes={shoulder,elbow,carpus,end};
   return saddler::through(nodes,v);
  };
  auto wing=[&](double u,double v){
   V q=leading(v);
   double chord=(.147+.031*sin(5.4*v))*(1.-.906*pow(v,4));
   return q+V{(.19-u)*chord,.017*sin(pi*u)-.019*u+.036*v*active*sin(beat+.553)*u,0};
  };
  m.surface(13,24,slate,22,wing,false);
  m.surface(8,16,0xd0d1c9,22,[&](double u,double v){
   return wing(1-u,v)-Y*(.003+.018*sin(pi*u)*(1-v*v));
  },false);
  for(int j=0;j<12;j++){
   double f=j/11.;
   V a=wing(.497,f*.647),b=wing(.975,f*.671)+V{-.054,-.013,s*.016};
   plume(m,[&](double v){return mix(a,b,v)+Y*(.009*sin(pi*v));},.062,tint(snow,.802+.082*rand01(j+7)),Z,5);
  }
  for(int j=0;j<10;j++){
   double f=j/9.;
   V root=wing(.725-.33*f,.471+.298*f),tip=wing(.782-.676*f,.736+.264*f)+V{-.044-.016*f,-.008,s*.062*f};
   auto shaft=[&](double v){return mix(root,tip,v)+Y*(.018*sin(pi*v))+X*(.012*sin(pi*v));};
   plume(m,shaft,.041,j<3?0x828b90:ink,X+Z*(.96*s),8);
   if(j>4)plume(m,[&](double v){return shaft(.867+.104*v)+Y*.002;},.017,snow,X+Z*(.96*s),3);
  }
  m.rod({-.127,-.026,.023*s},{-.211,-.039,.029*s},.006,0x885e44,0,6,.004);
 }
}
}
