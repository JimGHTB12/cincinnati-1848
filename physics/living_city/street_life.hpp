#pragma once
#include "gig.hpp"
namespace fourth{
inline void caseBag(Mesh&m,V hand,double t,double cycle){
 // Rolled leather grips, stiffened base and a single opening seam over
 // a woven travel bag. The bottom trails the wrist by a fraction of a step.
 double a=tau*cycle;
 double sway=.081*sin(a-1.53)+.032*cos(4.349*t+.541);
 auto place=m.local(pitch(sway,hand)*yaw(.076*sin(a+.3)-.064));
 for(int s:{-1,1}){
  auto loop=[&](double u){
   double x=-.114*cos(pi*u);
   return V{x,-.139+.143*sin(pi*u),s*(.035-.032*sin(pi*u))};
  };
  m.sweep(24,.0077,leather,24,loop,9,Z);
 }
 auto bag=[&](double u,double v){
  double a=tau*u,x=cos(a),z=sin(a),factor=coachwork::polygon(x,z,4.3);
  double pinch=1.-smooth((v-.59)/.41);
  double corr=.006*sin(7*a+4*v+.141)+.0032*sin(14*a-4.31*v+.379);
  return V{(.241+.018*pinch+corr)*factor*x,-.421+.288*v+.0034*sin(5*a),(.031+.081*pinch+corr)*factor*z};
 };
 constexpr int n=64,h=22;
 int first=m.faces.size();
 m.surface(n,h,0x82633e,21,bag,true,true);
 for(int i=0;i<n;i++)for(int j=0;j<h;j++){
  int k=first+2*(n*j+i);
  double a=tau*(i+.5)/n;
  double x=bag((i+.5)/n,(j+.5)/h).x;
  double tone=.873+.153*rand01(i+71*j)+.074*cos(2*a);
  C col=(j%7==1||j%7==6)?0x665134:(sin(27*x+1.123*cos(j*.76))<-.365?0x6a4134:0x8a6d47);
  m.colors[k]=m.colors[k+1]=life28::packed(tint(col,tone));
 }
 m.box({0,-.421,0},{.487,.029,.201},0x443223,24);
 for(double v:{.051,.963})m.sweep(60,.009,0x412d21,24,[&](double u){return bag(u,v);},7,Y);
 for(int s:{-1,1}){
  V p={s*.188,-.149,.032};
  m.rod(p,p+Z*.015,.014,0x9d7338,12,9);
 }
}
inline void passers(Mesh&m,double t){
 for(int id:{38,39}){
  threshold::Entry porch(id,t);
  auto frame=m.local(porch.axes());
  Person p=id==38?Person{38,WAISTCOAT,0x763e33,umber,.982}:Person{39,SHAWL,0x5c5243,olive,.924};
  human(m,p,t,porch.distance,porch.walk);
 }
 threshold::Traveller trip(t);
 V grip[2];
 {
  auto walk=m.local(yaw(0,{-287.02+trip.d,trip.level,trip.z}));
  human(m,{40,WAISTCOAT,0x76624e,ebony,1.027},t,trip.d,trip.walk,0,false,grip);
 }
 if(!socket08::active())caseBag(m,grip[1],t,stride::Law(40,1.027,false).phase(trip.d));
}
}
