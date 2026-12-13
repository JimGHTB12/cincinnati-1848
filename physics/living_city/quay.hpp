#pragma once
#include "vehicles.hpp"
#include "burden17.hpp"
namespace quay {
void handbarrow(Mesh&m,bool mobile=false,double travel=0.,double loadTime=0.){
 for(int s:{-1,1}){
  m.beam({-1.652,.596,.353*s},{1.06,.264,.162*s},.066,.059,wood);
  m.rod({-1.66,.598,.354*s},{-1.951,.632,.369*s},.031,0x5a3b27,3,9,.024);
  m.beam({-.61,.467,.277*s},{-.702,.006,.294*s},.071,.056,wood);
  m.beam({-.702,.013,.294*s},{-.217,.461,.247*s},.035,.024,iron,5);
  for(int i=0;i<3;i++)
   m.box({-.09,.592+i*.099,.368*s},{1.261,.092,.041},tint(0x936e4b,.79+.083*i));
  for(double x:{-.651,.471})m.box({x,.684,.406*s},{.057,.412,.041},0x62422d);
 }
 m.box({-.09,.509,0},{1.281,.077,.782},wood);
 m.box({.516,.669,0},{.058,.341,.713},wood);
 m.rod({.922,.29,-.211},{.922,.29,.211},.036,iron);
 wheel(m,{.922,.287,0},.287,travel,0x65492e,false,!mobile);
 if(!mobile)m.box({1.244,.043,0},{.126,.086,.268},wood);
 if(!mobile)m.box({.579,.044,0},{.13,.088,.253},wood);
 if(mobile)burden17::emit(m,loadTime);
 else bale(m,{-.09,.55,0},3);
}
void covered(Mesh&m,int n){
 int count=2+n%3;
 for(int j=0;j<count;j++){
  crate(m,{.992*j,0,0},j*9+n);
  crate(m,{.992*j,.562,0},j*9+n+3);
 }
 // Sheet falls over the ends, then curves under the weights of three ropes.
 double span=.992*(count-1)+.98;
 C cloth=n%2?0x8e866e:0x625d50;
 auto sheet=[&](double u,double v){
  double x=span*u-.49;
  double crease=.038*sin(27*x+.62*sin(13*v)+n)+.011*cos(57*x-4*v);
  double sag=.021*(1+cos(tau*(x+.492)/.992));
  double band=abs(2*v-1),drop=smooth((band-.584)/.416);
  double y=1.175-sag+crease*.25-drop*(.671+.095*sin(6*u+n)+.041*cos(16*u));
  double z=(2*v-1)*.638*(1-.24*drop)+drop*crease;
  return V{x,y,z};
 };
 m.surface(count*23,26,cloth,10,sheet,false);
 fabric(m,count*23,26,span,2.3,living_fibres::flax,n,cloth);
 for(int s:{0,1}){
  m.surface(26,12,cloth,10,[&](double u,double v){
   V p=sheet(s,u);
   return p+V{(2*s-1)*v*(.063+.017*cos(22*u)),v*(.419-p.y),.023*sin(4.82*u)*v};
  },false);
 }
 for(int i=0;i<count;i++){
  double u=(i+.46)/count;
  m.sweep(32,.011,hemp,15,[&](double v){
   V p=sheet(u,v);return p+V{0,.013,(v-.5)*.031};
  },6,X);
  for(double v:{0.,1.}){
   V a=sheet(u,v)+V{0,.013,(v-.5)*.031},b={a.x,.017,(v-.5)*1.29};
   m.rod(a,b,.011,hemp,15);m.box(b,{.23,.1,.19},0x786955,2);
  }
 }
}
void rack(Mesh&m,int n){
 int count=3+n%4;
 for(int s:{-1,1}){
  m.box({.335*(count-1),.066,.306*s},{.676*count,.132,.133},0x735034);
  for(int j=0;j<=count;j++)m.box({.67*j-.335,.182,.306*s},{.187,.106,.122},wood);
 }
 for(int i=0;i<count+(n%2)*(count-1);i++){
  int j=i%count,k=i/count;
  V center{.67*j+.335*k,.445+.57*k,-.43+.034*sin(i+n)};
  auto l=m.local({center,X,Z,Y*(-1)});barrel(m,{},n*73+i,true);
 }
}
void apron(Mesh&m){
 for(auto q:vector<V>{{54,.08,-47},{80,-.11,-56},{98,.051,-43},{126,-.274,-24},{148,.19,-55},{169,-.23,-34}}){
  auto l=m.local(slope(q.x,q.z,q.y));
  int n=int(q.x)/2;
  if(n%3==0)rack(m,n);
  else covered(m,n);
  if(n%2==0){
   for(int i=0;i<4;i++)bale(m,{i*.113-1.82,.654*(i/2),.732*(i%2)},n+i);
  }else {
   barrel(m,{-1.055,0,.044},n);
   barrel(m,{-1.762,0,-.115},n+3);
  }
  if(n==27||n==63){
   auto k=m.local(yaw(-.33,{-2.713,0,1.828}));
   handbarrow(m);
  }
 }
 {
  auto l=m.local(slope(67,-34,.225));handbarrow(m);
  coil(m,{-1.61,0,-1.396});
 }
 {
  auto l=m.local(slope(114,-49,-.074));rack(m,19);
  for(int i=0;i<2;i++){
   auto w=m.local(pitch(.07*i,{-1.23-i*.18,.617,.247*i})*Basis{{},X,{0,.95,-.312},{0,.312,.95}});
   wheel(m,{},.633,i*.4,0x705137,false,true);
  }
  m.beam({-1.22,.012,.21},{-1.22,1.108,-.037},.096,.087,wood);
 }
}
}
