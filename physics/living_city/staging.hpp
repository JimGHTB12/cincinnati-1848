#pragma once
#include "vehicles.hpp"
#include "laundry.hpp"
#include "flight.hpp"
#include "deckline.hpp"
#include "messenger.hpp"
#include "sunday.hpp"
#include "carry.hpp"
#include "street_life.hpp"

void columbia(Mesh&m,const double* cache){
 m.sweep(64,.009,hemp,15,laundry::line);
 for(int j=0;j<laundry::garments;j++){
  double w=laundry::width(j),len=laundry::drop(j);
  auto cloth=[&](double u,double v){
   V p=laundry::sample(cache+j*laundry::count*3,u,v);
   p.z+=.004*sin(9*tau*u+v*3)*v;
   return p;
  };
  m.surface(32,18,j==2?0x998d78:j==4?0xc3c0ac:0xe2dac7,10,cloth,false);
  fabric(m,32,18,w*13.4,len,living_fibres::flax,j,j==2?0x998d78:j==4?0xc3c0ac:0xe2dac7);
  for(double a:{.017,.983}){
   V p=cloth(a,0);m.rod(p-Y*.06,p+Y*.04,.011,wood,3,7);
  }
  m.surface(32,1,0xc4bba6,10,[&](double u,double v){return cloth(u,.951+.034*v)+Z*.002;},false);
 }
}
void bird(Mesh&m,double t,int id,bool gull){
 double q=id*2.399963,rate=.32+.099*sin(q),a=t*rate+q;
 double x=60+(id%2?-18:3)+(18+7*sin(q))*cos(a)+.92*t;
 double z=47+(15+3*sin(q))*sin(a);
 double y=6.58+3*sin(q+.33*t)+1.36*cos(2*a+q)+.7*id;
 double dir=atan2((15+3*sin(q))*rate*cos(a),.92-(18+7*sin(q))*rate*sin(a));
 double tilt=.39+.22*cos(2*a);
 auto l=m.local(yaw(dir,{x,y,z},gull?1:.417)*Basis{{},X,{0,cos(tilt),sin(tilt)},{0,-sin(tilt),cos(tilt)}});
 C c=gull?0xd8d6c8:0x363638;
 m.oval({},{.201,.061,.068},c,10);
 m.oval({.163,.033,0},{.077,.063,.061},c,10);
 m.rod({.211,.034,0},{.301,.027,0},.022,gull?0xb79551:black,4,6,.004);
 for(int s:{-1,1}){
  double beat=(gull?21.:42.)*t+q+.88*sin(t*2.14+q);
  double blend=smooth(2.4*sin(2.247*t+q));
  auto wing=[&](double u,double v){
   double h=.18+.113*sin(pi*v)+blend*.676*sin(beat-1.96*v);
   double chord=(.181+.034*sin(pi*v))*sqrt(1.-.99*v);
   return V{.132*cos(pi*v-1.19)-.077-v*v*.14+chord*(u-.5),.651*v*sin(h)+.017*sin(pi*u),s*(.038+.66*v*cos(h))};
  };
  m.surface(4,10,gull?0xadaea9:c,10,wing,false);
  for(int j=0;j<6;j++){
   V b=wing(j/6.,.75+.03*j);
   m.patch(b,b+V{-.033,0,.02*s},wing(.35,1)+V{-.065*j/6,0,.022*s},wing(.56,1),0x474849,10);
  }
  m.patch({-.091,.026,0},{-.12,.019,s*.047},{gull?-.27:-.365,.046,.097*s},{-.24,.033,0},c,10);
 }
}
void live(Mesh&m,double t,const double*d,int group){
 auto actor=[&](Person p,double x,double z,double dir,bool talk=false,double dist=0.,double moving=0.,double y=-1.){
  V hands[2];
  {
   auto l=m.local(yaw(dir,{x,y<0?ground(z)+.011:y,z}));
   human(m,p,t,dist,moving,y<0?(z<-140?-.03:z<-76?-.065:-.15):0,talk,hands);
  }
  if(socket08::active())return;
  if(p.id==31)sunday::bag(m,hands[0],t,dist);
  if(p.id==4)exchange08::draw(m,t);
  if(p.id==5)stationer::folio(m,hands[1],t);
  if(p.id==28){
   gestures::line(m,hands[0],hands[1],t);
   messenger::draw(m,hands[0],hands[1],t);
  }
  if(p.id==29)deckline::draw(m,hands[1],t);
 };
 if(!group||group==1){
  landau(m,t,d[5],d[6]);
 }
 if(!group||group==2)wagon(m,t,d,true);
 if(!group||group==3){
  wagon(m,t,d,false);
  porter::carry(m,t);
  actor({3,WAISTCOAT,0x564135,umber,1.015},32.688,-61.12,-1.172);
  actor({4,FROCK,0x393331,olive,1.061},15.688,-65.456,.204,true);
  actor({5,FROCK,0x3c463e,rose,.961},17.163,-65.329,2.87,true);
  actor({6,WAISTCOAT,0x715041,ochre,.938},14.697,-64.426,-.287);
  actor({7,LINEN,cream,ebony,1.013,true},26.09,-75.15,1.248,true,0,0,11.39);
  actor({8,LINEN,0xa8a292,olive,.977,true},27.42,-75.15,1.916,true,0,0,11.405);
  actor({9,WAISTCOAT,0x523c31,rose,1.011},26.61,-73.365,-1.747,true);
  double d0=1.024*(t-35)+.093*sin(t*1.258);
  actor({10,SHAWL,0x52483d,olive,.957},24+d0,-67.95,0,false,d0,1.);
  double d1=d0+.105*sin(.674*t+.71)-.257*gestures::cue(t,33.824,37.946,1.778,1.991);
  actor({11,FROCK,0x353036,ochre,1.05},24.646+d1,-66.818,0,false,d1,1.);
 }
 if(!group||group==4){
  // Along the surveyed clear strip between stack and starboard guard.
  auto b=deckline::walk(t);
  actor({29,LINEN,0xbca686,ochre,1.042},b.x,b.z,-.032,false,b.d,b.walk,7.625);
  actor({28,LINEN,0xc7b692,umber,1.013},38.857,18.48,pi*.5,false,0,0,4.95);
  actor({26,LINEN,0xb6a88a,olive,1.018},65.04,-33.685,-.937,true);
  actor({27,WAISTCOAT,0x5b5040,umber,.978},65.09,-35.049,1.187,true);
  actor({12,LINEN,0xb3a995,umber,1.014},64.5,14.45,2.529,false,0,0,1.82);
  actor({13,LINEN,0xccbda1,olive,.974},48.5,16.55,.424,true,0,0,4.95);
  actor({14,WAISTCOAT,0x625543,ebony,1.018},50.2,16.55,2.63,true,0,0,4.95);
 }
 if(!group||group==5){
  actor({15,FROCK,0x312e2e,olive,1.028},-28.474,-85.953,-2.11,true);
  actor({17,FROCK,0x414343,rose,.992},-29.578,-86.774,.269,true);
  actor({18,WAISTCOAT,moss,umber,.981},-28.662,-87.235,1.933,true);
  double dist=1.14*(t-42)+.119*sin(t*1.328);
  // Brief check over the shoulder at the sound of the approaching team.
  double check=.771*smooth((t-41.5)/2.8);
  dist-=check;
  actor({20,SHAWL,0x784a3c,rose,.956},-39+dist,-94.251,0,false,dist,1.);
  double partner=dist+.104*sin(1.291*t)-.137*gestures::cue(t,42.12,45.2);
  actor({21,FROCK,indigo,olive,1.033},-38.32+partner,-93.128,0,false,partner,1.);
  actor({22,LINEN,0xb8ab91,ochre,.991},-16.19,-82.643,2.479,true);
  actor({23,WAISTCOAT,0x7a5e41,ebony,1.023},-17.38,-81.879,-.374,true);
 }
 if(!group||group==6){
  actor({24,FROCK,0x2c2927,rose,1.017},-37,-43,1.628);
  double f=smooth((4-t)/1.4)+smooth((t-10)/1.4);
  double dist=d[5]-4.05;
  actor({25,FROCK,0x3e3831,olive,.99},-43.864+dist,-55.6,0,false,dist,f);
 }
 if((!group||group==7)&&!socket08::active()){
  columbia(m,d+25);
  flight::glide(m,t);
  for(int j=0;j<9;j++)if(j!=1)bird(m,t,j,j==5);
 }
 if(!group||group==8){
  double distance=sunday::step(t);
  actor({31,SHAWL,0x3b5756,ochre,.944},-294.818+distance,-539.362,0,false,distance,1.);
  double d2=sunday::companion(t);
  actor({32,FROCK,0x433734,umber,1.013},-294.515+d2,-538.49,0,false,d2,1.);
  double u=sat((t-41.759)/14.63),walk=smooth(u/.105)*smooth((1-u)/.105);
  auto area=[](double v){return v<.105?v*v/.21:v-.0525;};
  double d3=16.167*(u<.5?area(u):.895-area(1-u));
  actor({33,WAISTCOAT,0x5c4130,rose,1.028},-281.268-.251*d3,-533.48-.968*d3,-1.8247,false,d3,walk);
  fourth::passers(m,t);
  fourth::gig(m,t);
 }
}
