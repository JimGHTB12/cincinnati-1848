#pragma once
#include "people.hpp"
// Street-level figures in the west clock study. +X points east. Single
// chime reaches these positions a little before it reaches the observer.
namespace sunday {
inline double step(double t){
 // Integrated speed. Both companions shorten their steps after the chime.
 auto ramp=[](double u){double x=sat(u);return x*x*x*(1.-.5*x)+max(0.,u-1.);};
 auto advance=[&](double a){
  return 1.108*a-.453*(.846*ramp((a-47.244)/.846)-1.173*ramp((a-49.724)/1.173))
          +.054*sin(2.104*a+.124*sin(1.553*a))+.081*cos(.841*a);
 };
 return advance(t)-advance(49.);
}
inline double companion(double t){return step(t)-.094*sin(t*1.921)-.016*sin(t*3.11);}
inline void bag(Mesh&m,V hand,double t,double stride){
 // Soft gathered reticule. Drawstrings remain attached to the palm and
 // converge at the free swinging neck of the bag.
 double phase=tau*::stride::Law(31,.944,true).phase(stride);
 double lag=.127*sin(phase-1.318)+.061*sin(t*3.997-.36);
 auto loc=m.local(pitch(lag,hand)*yaw(.271+.182*sin(phase-.49)));
 auto sack=[&](double u,double v){
  double a=u*tau,neck=smooth((v-.59)/.31);
  double fold=.066*sin(15*a+.367*v)+.081*cos(7*a-.578*v);
  double r=.014+.077*pow(sin(pi*(.005+v*.964)),.51)*(1-.58*neck);
  r*=1.+fold*(.44+.85*neck);
  return V{r*cos(a),-.343+.207*v+.0027*sin(6*a+.857*v),.634*r*sin(a)};
 };
 m.surface(52,26,0x574435,21,sack,true,true);
 for(double v:{.242,.303,.849,.929}){
  m.sweep(53,.002,0xae854c,21,[&](double u){return sack(u,v)*1.009;},5,Y);
 }
 for(int j:{0,1}){
  V q=sack(.5*j,.924);
  m.sweep(16,.003,0x95704b,15,[&](double u){return mix(V{},q,u)+V{.005,.004,.003}*sin(u*pi);},6,X);
 }
 for(int i=0;i<19;i++){
  double a=tau*rand01(i+143);
  V h=V{.013*cos(a),-.342,.008*sin(a)};
  m.rod(h,h+V{.013*cos(a)+.019*lag,-.041-.015*rand01(i+39),.016*sin(a)},.0013,0x987049,21,4);
 }
}
}
