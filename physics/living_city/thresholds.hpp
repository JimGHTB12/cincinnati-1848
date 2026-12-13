#pragma once
#include "mesh.hpp"
// Fixed entry points on the two measured sandstone stoops. Y values are
// triangle intersections from lab/context.py survey. In this frame local
// +X points out to the street, +Z runs left along the facade.
namespace threshold {
struct Step{
 double start,end,along,y;
 int foot;
};
#ifdef CAPTURE_STREET_STEPS
inline thread_local Step report[8];
inline thread_local int strikes=0;
#endif
struct Shoe{double along,y,pitch=0,lift=0,open=0;};
struct Entry{
 int id;
 double t;
 Shoe foot[2]{};
 double offset=0.,elevation=0.,distance=0.,shift=0.,lower=0.,walk=0.,turn=0.,lean=0.,arm=0.;
 bool active()const{return id==38||id==39;}
 Entry(int id,double t):id(id),t(t){
  if(!active())return;
  bool down=id==38;
  if(down){
   foot[0]={.409,28.3304};foot[1]={.129,28.335};
  }else{
   foot[0]={-.214,28.3108};foot[1]={-.387,28.3108};
  }
  auto to=[&](Step a){
#ifdef CAPTURE_STREET_STEPS
   report[strikes++]=a;
#endif
   double u=sat((t-a.start)/(a.end-a.start)),q=smooth(u);
   double air=sin(pi*u);
   double side=a.foot;
   double weight=smooth((t-a.start+.205)/.263)*smooth((a.end+.233-t)/.249);
   Shoe &p=foot[(a.foot+1)/2];
   double dx=a.along-p.along;
   p.along+=dx*q;
   p.y+=(a.y-p.y)*smooth((u-.298)/.702);
   p.pitch+=(-.28+.49*u)*air;
   p.lift+=(down?.075:.058)*air*air;
   p.open+=.029*air;
   distance+=.5*q*dx;
   shift-=.044*side*weight;
   lower+=.042*air+.027*exp(-pow((t-a.end-.052)/.121,2));
   walk+=air;
   arm+=side*weight;
   turn+=.073*side*air;
   lean-=.067*weight;
  };
  if(down){
   to({46.863,47.427,.796,28.1842,1});
   to({47.541,48.073,1.029,28.0444,-1});
   to({48.204,48.687,1.548,28.0001,1});
   to({48.762,49.246,2.105,27.9795,-1});
   to({49.405,49.867,2.298,27.9728,1});
   turn+=.397*gestures::cue(t,49.012,54.638,.88,1.141);
   lean-=.048*gestures::cue(t,45.471,47.052,.633,.882);
  }else{
   to({47.555,48.024,.231,28.3096,1});
   to({48.139,48.524,.374,28.3071,-1});
   turn-=.317*gestures::cue(t,48.102,52.967,1.294,.74);
   lean-=.058*gestures::cue(t,48.131,51.815,.82,.904);
  }
  offset=.5*(foot[0].along+foot[1].along);
  elevation=.5*(foot[0].y+foot[1].y);
 }
 Basis axes()const{
  return yaw(pi/2,{id==38?-221.164:-250.898,elevation,(id==38?-551.807:-551.027)+offset});
 }
 void shoe(V& p,double& pitch,double& toe,double scale,int s)const{
  Shoe a=foot[(s+1)/2];
  p={(a.along-offset)/scale,.082+(a.y-elevation+a.lift)/scale,s*(.106+a.open)};
  pitch=a.pitch;toe=s*(.124+.091*gestures::cue(t,49.,54.));
 }
};
struct Traveller{
 double d,walk,z,level;
 explicit Traveller(double t){
  // South sidewalk. Use the flagstone surface, not the roadway DEM.
  double x=sat((t-44.862)/8.1),r=smooth(x/.129)*smooth((1.-x)/.116);
  auto area=[](double x,double k){return x<k?k*pow(x/k,3)*(1-.5*x/k):x-.5*k;};
  double path=(x<.5?area(x,.129):.8775-area(1-x,.116))*8.1;
  d=-.596+1.017*path+.049*sin(path*2.459)-.011*cos(path*4.319);
  walk=r;
  z=-527.079-.032*sin(.495*d);
  level=27.302+.0013*sin(2.79*d)-.03*(z+527.079);
 }
};
}
