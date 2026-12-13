#pragma once
#include "quay.hpp"
#include "porter.hpp"
namespace porter {
inline void carry(Mesh&m,double t){
 State s(t);
 if(!socket08::active())cobble(m);
 auto place=m.local(yaw(s.steer,s.position()));
 V ground=m.root({3.07,0.,0.});
 double hub=axle(ground)-m.root.o.y;
 double tilt=atan(-.15*sin(s.steer))-.084*s.lift+s.pitchLoad();
 double bank=s.rollLoad();
 auto bed=[&](double slope,double roll){
  Basis axleFrame{{},X,{0,cos(roll),sin(roll)},{0,-sin(roll),cos(roll)}};
  return pitch(slope,{3.07,hub,0})*axleFrame*Basis{{-.922,-.287,0}};
 };
 if(s.lift<1.){
  // Park on three points even on the crossfall. Fit the four lower
  // corners of each stand against the same ground patch as the boots.
  // Distance is constant throughout both the lift and the set-down.
  double pitch0=atan(-.15*sin(s.steer)),roll0=.125;
  for(int j=0;j<5;j++){
   Basis frame=m.root*bed(pitch0,roll0);
   auto clearance=[&](int k){
    V end{-.702,.006,.294*k};
    Basis foot=vertical(end,end-V{-.61,.467,.277*k});
    double low=1.;
    for(int i:{-1,1})for(int h:{-1,1}){
     V p=frame(foot({.0355*i,0,.028*h}));
     low=min(low,p.y-support::patch(p.x,p.z));
    }
    return low;
   };
   double left=clearance(-1),right=clearance(1);
   pitch0+=(left+right)/(2.*1.624);
   roll0+=(right-left)/.588;
  }
  tilt+=(pitch0-atan(-.15*sin(s.steer)))*(1.-s.lift);
  bank+=roll0*(1.-s.lift);
 }
 Basis cart=bed(tilt,bank);
 Basis targets[2];
 {
  auto frame=m.local(cart);
  if(!socket08::active())quay::handbarrow(m,true,s.d,t);
  for(int k:{-1,1}){
   V end={-1.834,.618,.364*k};
   targets[(k+1)/2]=grip37::barrel(m.root,end,k);
#ifdef CAPTURE_LIVING_POSE
   if(measured::observer){
    auto& palm=measured::observer->side[(k+1)/2];
    palm.bar=m.root(end+V{.002,-.0005,0});
    palm.axis=m.root.vec({.118,-.013,-.006*k}).unit();
   }
#endif
   if(socket08::active())continue;
   // Dull, abraded strips of hand leather sit at the loaded grasp.
   m.rod(end+V{-.057,.006,.003*k},end+V{.061,-.007,-.003*k},.0297,0x583621,24,15);
   for(int j:{-1,1}){
    V p=end+V{.064*j,-.007*j,-.003*k*j};
    m.rod(p-X*.006,p+X*.003,.0312,0x393127,5,13);
   }
  }
 }
 V grip[2];
 human(m,{37,LINEN,0x944936,ebony,1.007},t,s.d,s.run,-.15,false,grip,0.,0.,false,nullptr,targets);
}
}
