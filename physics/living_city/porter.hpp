#pragma once
#include "mesh.hpp"
#include "stride.hpp"
namespace porter {
// Crown of one proud stone on the wheel track. Centre and radius are
// in world metres. The inflated sphere first meets the DEM-supported
// 287 mm wheel at 35 + 10/24 seconds. Its underside is buried in the fill.
constexpr V crown{20.932966776,8.777868269,-58.888491176};
constexpr double radius=.112,knock=850./24.;
inline double axle(V p){
 double base=support::hub(p.x,p.z,.287);
 double x=p.x-crown.x,z=p.z-crown.z,r=.287+radius;
 double height2=r*r-x*x-z*z;
 return height2>0.?max(base,crown.y+sqrt(height2)):base;
}
inline void cobble(Mesh&m){
 // The render mesh and rolling support share the same circular section.
 m.surface(36,13,0x827668,19,[](double u,double v){
  double a=tau*u,b=.19+1.366*v;
  V q{cos(a)*cos(b),sin(b),sin(a)*cos(b)};
  // Keep the wheel track true and weather the exposed flanks.
  double edge=smooth((abs(.31*q.x+.951*q.z)-.18)/.52);
  double wear=edge*(.06+.035*sin(3*a+2*b)+.021*cos(7*a-3*b));
  return crown+q*(radius*(1.-wear));
 },true,true);
}
// The lift, rolling motion and set-down use a single integrated distance
// function. Released hands and load can be sampled in either direction.
struct State{
 double t,grip,lift,run,d,steer,weight;
 explicit State(double t):t(t){
  grip=gestures::cue(t,30.413,41.278,.813,.751);
  lift=gestures::cue(t,31.191,40.514,.634,.792);
  constexpr double begin=31.873,end=39.81;
  double u=sat((t-begin)/(end-begin));
  run=smooth(u/.119)*smooth((1-u)/.153);
  auto area=[](double u,double k){return u<k?k*pow(u/k,3)*(1.-.5*u/k):u-.5*k;};
  double route=u<.5?area(u,.119):.864-area(1.-u,.153);
  d=7.971*route/.864+.055*sin(6.34*route);
  steer=-.301+.0081*sin(.842*d);
  weight=grip*(1.-lift);
 }
 V position()const{
  double x=14.357+.955*d,z=-56.847-.296*d;
  return {x,ground(z)+.011,z};
 }
 // Wheel height relative to a short moving chord across the pitching.
 // Leave the axle on the actual rolling support. The pair of arms takes
 // only a fraction of the fast vertical motion of the rim.
 double bump(double lag)const{
  State sample(t-lag);
  auto at=[&](double offset){
   V p=sample.position()+yaw(sample.steer).i*(3.07+offset);
   return support::hub(p.x,p.z,.287)-ground(p.z)-.287;
  };
  return at(0)-.25*(at(-.114)+at(.114)+at(-.198)+at(.198));
 }
 // The wheel pivots about the stone first, then the wrists yield.
 double yield()const{
  return gestures::cue(t,knock+.014,knock+.374,.116,.244);
 }
 double recoil()const{
  return gestures::cue(t,knock+.183,knock+.611,.164,.264);
 }
 double phase()const{return tau*stride::Law(37,1.007,false).phase(d);}
 // The downward velocity of the hands follows yielding at the knee.
 // Forward leverage is 2.756 m from wheel centre to leather grips.
 double pitchLoad()const{
  if(!run)return 0;
  double a=phase();
  // Arms are suspended under load. A limited amount of wheel travel
  // reaches the wrists through the spring of the ash handles.
  double travel=.017*cos(2*a-1.25)+.009*sin(a+.13)+.002*sin(4*a-1.54);
  double irregular=.83*bump(0)+.51*bump(.048)-.39*bump(.119);
  return run*(travel+irregular-.030*yield()+.017*recoil())/2.756;
 }
 double rollLoad()const{
  double a=phase();
  return .063*lift+run*(.023*sin(a-.86)+.009*sin(2*a-.19));
 }
 void stoop(V&pelvis)const{
  double a=phase();
  pelvis.x+=.034*lift+.019*yield()-.081*weight+run*(.021*sin(2*a-.23)-.011*cos(a-.582));
  pelvis.y-=.032*lift+.014*yield()-.008*recoil()+.219*weight+run*(.007+.013*cos(2*a-.79)+.006*cos(4*a-1.33)+.69*bump(.091));
  pelvis.z-=run*(.012*sin(a-.61)+.006*cos(2*a-.55));
 }
 void spine(double& turn,double& lean,double& cant)const{
  double a=phase();
  // Deeper hip hinge on delivery and a torsional response to alternate
  // single support. The shoulders reach forward while the pelvis yields.
  lean-=.378*lift+.062*yield()-.039*recoil()+.697*weight+run*(.053*cos(2*a-1.86)+.021*cos(a-.05)+.56*bump(.149));
  turn=turn*(1.-.74*grip)+run*(.063*cos(a-.63)-.013*sin(2*a-.44));
  cant+=.032*lift+run*(.047*sin(a-.73)+.009*cos(2*a-1.33));
 }
 void shoulder(V& p,int side)const{
  double a=phase();
  p.x+=.012*lift-.029*yield()+.012*recoil()+run*(.021*side*cos(a-.72)+.009*cos(2*a-1.16));
  p.y-=.009*lift+.009*yield()+run*(.009*cos(2*a-1.15)+.006*side*sin(a-.77)-.47*bump(.075));
 }
 void arm(V&pole,int side)const{
  double a=phase();
  // Downward, slightly behind the rib cage. Keep the inner elbows
  // apart only by the span of the two leather grips.
  V held{-1.+.064*cos(2*a-1.77),-.46+.092*sin(2*a-1.26),
    side*(.221+.058*sin(a-.97)+.212*yield())};
  pole=mix(pole,held,lift);
 }
};
inline V toLocal(const Basis& frame,V world){
 V d=world-frame.o;
 return {d.dot(frame.i)/frame.i.dot(frame.i),d.dot(frame.j)/frame.j.dot(frame.j),d.dot(frame.k)/frame.k.dot(frame.k)};
}
}
