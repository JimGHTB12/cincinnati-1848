#pragma once
#include "vehicles.hpp"
#include "thresholds.hpp"
namespace fourth {
// A one-horse two-wheeler. American leather braces and diagonal mounting
// rails after the early 19th-century vehicle described on page 10 of the
// Shelburne catalogue. Position, motion, driver and trim are interpretive.
struct Passage{
 double t,d,speed,heading;
 V root;
 static constexpr double halfTrack=.749,radius=.726,station=-2.544;
 static constexpr double begin=44.68,end=53.257,up=1.204,down=1.196;
 static double along(double t){
  double u=clamp(t-begin,0.,end-begin);
  auto integral=[](double x,double k){
   double v=min(1.,x/k);
   return k*v*v*v*(1.-.5*v)+max(0.,x-k);
  };
  return u<3?integral(u,up):(end-begin-.5*(up+down)-integral(end-begin-u,down));
 }
 explicit Passage(double t):t(t){
  double u=along(t)-along(46.);
  speed=smooth((t-begin)/up)*smooth((end-t)/down);
  d=1.413*u+.073*sin(2.33*u)-.038*sin(4.61*u);
  heading=atan2(-4.83,7.);
  double x=-275.20+d*cos(heading),z=-530.86+d*sin(heading);
  root={x,ground(z)+.012,z};
 }
 Basis frame()const{return yaw(heading,root);}
 double hub(int side)const{
  V foot=frame()({station,0,side*halfTrack});
  double top=-100;
  for(int j=-7;j<=7;j++){
   double dx=j/64.;
   V q=foot+frame().i*dx;
   top=max(top,support::patch(q.x,q.z,.018)+sqrt(radius*radius-dx*dx));
  }
  return top-root.y;
 }
};
constexpr C frameDye=0x362e26,bodyDye=0x2a2623,piping=0x96704a;
inline void gig(Mesh&m,double t){
 Passage run(t);
 auto here=m.local(run.frame());
 double y0=run.hub(-1),y1=run.hub(1);
 double phase=tau*run.d/1.74;
 double h=.5*(y0+y1)-run.radius;
 double slope=atan2(y1-y0,2*run.halfTrack);
 double rattle=run.speed*(.0046*sin(17.37*run.d+.46*sin(4.14*run.d))+.0026*sin(7.3*run.d));
 double dip=run.speed*(.0082*sin(phase*2-1.47)+.006*sin(3.21*run.d));
 double roll=slope+.0063*run.speed*cos(phase-.46)+.53*rattle;
 Basis bank{{},X,{0,cos(roll),sin(roll)},{0,-sin(roll),cos(roll)}};
 Basis seat=pitch(.011+dip,{run.station,h+dip+rattle,0})*bank;
 V grips[2];
 {
  auto rider=m.local(seat);
  {
   auto mount=m.local({{.042,.882,.026}});
   human(m,{41,FROCK,0x4a433c,olive,1.009,true,true},t,0.,0.,0.,false,grips,.011*sin(2*phase)*run.speed,roll);
  }
  if(socket08::active())return;
  // Curved seat pan, folded edge, rounded leather bolster, and a gently
  // inclined back. A shoulder of rolled hide protects each inner corner.
  const Ring pan[]={{.991,.132,.319,-.021},{1.016,.223,.436,-.019},{1.079,.272,.508,-.012},
     {1.16,.305,.533,-.006},{1.211,.313,.547,-.004},{1.227,.321,.555,-.004}};
  coachwork::mould(m,pan,bodyDye,25,4.8,54);
  const Ring seatPad[]={{1.211,.299,.536},{1.223,.316,.544},{1.267,.307,.534},
                     {1.296,.289,.521},{1.313,.223,.477}};
  coachwork::mould(m,seatPad,0x463128,25,5.4);
  auto back=[](double u,double v){
   double a=pi*(u-.5);
   double z=.531*sin(a);
   double x=-.301+.328*pow(abs(sin(a)),4.5)-.081*v;
   return V{x,1.154+v*(.488-.149*pow(abs(sin(a)),2.48)),z};
  };
  m.surface(64,19,bodyDye,24,back,false);
  for(double v:{.0,.136,.947,1.}){
   m.sweep(61,v==1.?.019:.006,v==.947?piping:0x35271e,24,[&](double u){return back(u,v);},8,Y);
  }
  for(int j=-9;j<=9;j++){
   double u=.5+j/21.;
   V p=back(u,.831);
   m.oval(p-X*.004,{.0074,.0067,.0067},0x946f40,12,8,5);
  }
  for(int side:{-1,1}){
   double s=double(side);
   m.cord({{.061,1.194,s*.52},{.093,1.411,s*.533},{-.07,1.498,s*.524},{-.237,1.461,s*.456}},.019,frameDye,25,9);
   m.beam({.337,.852,s*.395},{.237,1.133,s*.394},.043,.039,bodyDye,25);
   m.beam({-.224,1.061,s*.397},{.687,.862,s*.397},.038,.039,bodyDye,25);
  }
  for(int j=0;j<4;j++)m.box({.421+.108*j,.874,0},{.106,.027,.877},tint(frameDye,.879+.042*j),25);
  m.rod({.806,.89,-.468},{.806,.89,.468},.014,0x876432,12,9);
  auto dash=[](double u,double v){
   double z=2*u-1;
   return V{.805+.041*sin(pi*v)-.075*v*v+.063*z*z,
      .881+(.38+.034*(1.-z*z))*v,z*(.421+.02*v)};
  };
  m.surface(38,17,0x30211c,24,dash,false);
  m.sweep(38,.014,frameDye,25,[&](double u){return dash(u,1.);},9,Y);
 }
 V axle[2];
 for(int s:{-1,1}){
  V hub={run.station,s>0?y1:y0,s*run.halfTrack};
  axle[(s+1)/2]=hub;
  wheel(m,hub,run.radius,run.d,0x583826,false);
  auto shaft=[&](double u){
   array<V,6> path{{{run.station-.611,hub.y+.136,s*.473},{run.station-.08,hub.y+.09,.511*s},
          {-1.944,.874+h,.48*s},{-1.203,.957+.34*h,.447*s},{-.088,1.134,.435*s},{.666,1.155,s*.391}}};
   return saddler::through(path,u);
  };
  m.sweep(39,.039,frameDye,25,shaft,11,Y,.561);
  m.sweep(35,.0027,piping,25,[&](double u){return shaft(u)+Z*(s*(.039-.017*u));},5,Y);
  for(double u:{.143,.235,.318,.451,.747,.941}){
   m.rod(shaft(u-.0041),shaft(u+.0041),(.042-.015*u),0x57493a,5,11);
  }
  // The diagonal rails hinge at the running gear. Slings support the
  // sprung chair all the way through a wheel strike.
  V root=shaft(.204),tip=shaft(.042)+V{-.022,.487,0};
  m.beam(root,tip,.056,.046,frameDye,25);
  m.rod(root-Z*.053,root+Z*.053,.029,0x715338,12,11);
  m.rod(tip-Z*.044,tip+Z*.044,.019,0x544032,5,10);
  V rear=seat({-.207,1.064,.439*s});
  saddler::strap(m,[&](double u){return mix(tip,rear,u)-Y*(.048*sin(pi*u));},.056,Z*s,15,.013,true);
  V front=seat({.217,1.156,s*.438});
  m.rod(front,shaft(.331),.018,0x4d4037,5,9);
  V end={-1.621,.782,.325*s};
  m.rod(shaft(.441),end,.022,iron,5,9);
  m.rod(end-Z*.021,end+Z*.021,.031,0x614734,12,9);
  m.rod(shaft(.84),V{.287,1.215,s*.388},.022,leather,24,11);
  saddler::strap(m,[&](double u){
   return mix(shaft(.716),V{-.694,1.134,s*.331},u)+V{-.021,-.089,.021*s}*sin(pi*u);
  },.039,Z*s,18,.007,true);
 }
 m.rod(axle[0],axle[1],.044,0x494037,5,13);
 m.rod({-1.621,.782,-.352},{-1.621,.782,.352},.029,frameDye,25,11);
 // The existing ungraded horse path accepts a complete sampled y via
 // the public contact map, with grade only as the fallback for the dray.
 horse(m,horsePath(t,run.d,run.speed,0,-.15),3,grips);
}
}
