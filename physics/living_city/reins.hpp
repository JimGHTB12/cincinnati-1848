#pragma once
#include "carter.hpp"
#include "traces.hpp"
namespace carter {
inline void drivingLine(Mesh&m,V body,V bit,V hand,double a,int s,double t,int id,double lower,const Motion& cue,const tack08::Mount& saddle){
 // The rein bears on a brass terret, keeping the loose leather clear of
 // the croup and the near withers. A raised and gathered hand extracts
 // slack above the driver's knee while the bit end follows the nod.
 V side=Z*s;
 V guide=saddle.guide();
 V breast=saddle.breast();
 for(V p:{guide,breast}){
  V towards=(p.x>0?X:V{.85,.02,s*.075}).unit();
  V cross=towards.cross(Y).unit();
  tack08::loop(m,p,cross*.0257,Y*.0244,.00388,0xac8450,36);
  bool front=p.x>body.x+.3;
  V foot=front?saddle.collar.at(.386,.043):saddle.girth.at(.238,.013);
  m.rod(p-Y*.024,foot,.0068,0x966e3c,12,12,.0093);
  m.oval(foot,{.021,.012,.019},0x4e321f,24,17,7);
  m.oval(foot+Y*.008,{.014,.008,.012},0xad8547,12,14,7);
 }
 double pulse=.012*sin(2*a+.73*s+.87*id+.81*t);
 auto cheek=[&](double u){
  V p=mix(bit,breast,u);
  p.z+=.073*s*sin(pi*u);
  p.y-=(.031+.017*lower-.019*cue.take+.017*cue.spill+pulse)*sin(pi*u);
  return p;
 };
 auto shortRein=[&](double u){
  return mix(breast,guide,u)+(side*.02-Y*(.032+.011*cue.spill-.017*cue.take))*sin(pi*u);
 };
 auto back=[&](double u){
  V p=mix(guide,hand,u);
  double lift=.116+.035*lower-.119*cue.take+.052*cue.spill+.042*cue.impact+pulse;
  if(id==2){
   double q=max(0.,t-surface-u*.081);
   // Leather travels from the guide to the wrist on release, then
   // takes tension in the reverse direction. Endpoints stay pinned.
   double spill=gestures::cue(t-u*.094,plant-.265,plant+.153,.213,.205);
   double draw=gestures::cue(t-(1.-u)*.065,plant-.017,plant+.455,.144,.328);
   lift+=(s>0?1.:.58)*(.147*spill-.056*draw);
   p.z+=s*.041*spill*sin(pi*u);
   lift+=.093*sin(11.9*q)*exp(-4.28*q)*smooth(q/.046)
          +.034*cue.spill-.012*cue.take;
  }
  p.y-=max(.008,lift)*sin(pi*u);
  p.z+=s*(.149+.021*sin(2.24*t-u))*sin(pi*pow(u,.728));
  if(id==2){
   // A loose rein rides outside the haunch instead of cutting through
   // it. The envelope follows the barrel in local horse space. Ease
   // both ends back into the exact terret and closed-fist sockets.
   double dx=p.x-body.x+.677,dy=p.y-body.y-1.234;
   double width=.418-.31*dx*dx-.64*dy*dy;
   double overlap=width-s*(p.z-body.z);
   double span=smooth(u/.276)*smooth((1.-u)/.461);
   p.z+=s*span*.5*(overlap+sqrt(overlap*overlap+.000625));
  }
  return p;
 };
 saddler::strap(m,cheek,.016,side,23,.005,false,0x37251b);
 saddler::strap(m,shortRein,.016,side,14,.005,false,0x3d2b1e);
 saddler::strap(m,back,.018,side,29,.006,false,0x442c1d);
 // An overlapping, doubled cheek return through the bit ring.
 saddler::strap(m,[&](double u){return cheek(u*.139)+side*(.0061+.0015*sin(pi*u));},.017,side,9,.004,true);
 saddler::buckle(m,cheek(.113)+side*.002,cheek(.124)-cheek(.102),s,.022);
 if(id==2){
  // Closed hand to the driver's lap, with a change in length as he pulls.
  auto loop=[&](double u){
   return hand+V{-.173*u+.026*sin(pi*u),-.052*u-(.117+.102*cue.take-.048*cue.ease+.063*cue.catchLine)*sin(pi*u),s*.072*sin(pi*u)+.013*s*u};
  };
  saddler::strap(m,loop,.015,side,17,.004,false,0x3d271d);
 }
}
}
