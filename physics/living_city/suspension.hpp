#pragma once
#include "contact.hpp"

// Four corners under one coach body. Outputs are local to the horse team's
// translating frame. The raw hub supports are shared with the CSV exporter.
namespace ride {
constexpr double az[2]={-2.14,-3.976},radius[2]={.496,.696};
constexpr V centre={-3.058,.834,0};
struct State{
 double hub[2][2],heave,rock,bank,seat,brace,roll;
 Basis frame()const{
  double c=cos(bank),s=sin(bank);
  return pitch(rock,centre+Y*heave)*Basis{{},X,{0,c,s},{0,-s,c}}*Basis{centre*(-1)};
 }
};
// Same integrated advance as contacts.carriage. Time is continuous including
// an interval before shot start, so the estimator has no frame-zero impulse.
double distance(double t){
 auto d=[](double t,double stop){
  double q=clamp(stop-t,0.,1.5);
  return stop-.75-q*q/3+min(0.,t-stop+1.5);
 };
 double q=d(t,4)-d(11.5-t,1.5)+.75;
 return 1.22*q+.047*sin(2.1*q)+.12*sin(.77*q);
}
struct Damper{
 double x=0,v=0;
 // Linear spring and viscous damper driven by moving base displacement y.
 // Semi-implicit integration retains first-order displacement continuity.
 double step(double y,double w,double zeta,double dt,bool first){
  if(first)x=y;
  v=(v+w*w*(y-x)*dt)/(1.+2*zeta*w*dt);
  x+=v*dt;
  return x;
 }
};
State solve(double t,double x,double y){
 State out{};
 // Subsample using *absolute* tick numbers for shutter continuity. Two
 // seconds at neutral damping leaves <0.05% of initial deflection.
 constexpr int Hz=96;
 double f=t*Hz;
 int it=int(floor(f));
 Damper heave,rock,bank,cushion,torso,tilt;
 for(int q=it-216;q<=it+1;q++){
  bool first=q==it-216;
  double dt=(q==it+1?f-it:1.)/Hz;
  double at=x+distance(q==it+1?t:q/double(Hz))-distance(t);
  double dx=0,dy=0,dz=0;
  for(int j:{0,1})for(int s:{0,1}){
   double b=support::hub(at+az[j],-108.+(2*s-1)*.8,radius[j])-y;
   out.hub[j][s]=b;
   double d=b-radius[j];
   dx+=d*(j?-1:1);dy+=d;dz+=d*(s?-1:1);
  }
  // Corner average and pitch/roll moments, with the wheel spacing retained.
  double previous=heave.v+.95*rock.v;
  out.heave=heave.step(dy*.25,14.28,.307,dt,first);
  out.rock=rock.step(dx/(2*1.836),15.2,.277,dt,first);
  out.bank=bank.step(dz/(2*1.60),16.3,.356,dt,first);
  double seat=out.heave+.95*out.rock;
  out.seat=cushion.step(seat,22.4,.32,dt,first)-seat;
  double accel=(heave.v+.95*rock.v-previous)/max(1e-6,dt);
  out.brace=torso.step(-out.rock-.029*accel,12.71,.392,dt,first);
  out.roll=tilt.step(-.73*out.bank,8.4,.42,dt,first);
 }
 return out;
}
}
