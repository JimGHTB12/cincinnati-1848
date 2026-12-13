#pragma once
#include "mesh.hpp"
#include "cooper.hpp"
Basis slope(double x,double z,double dir=0){
 double g=z<-76?.065:.15;
 return Basis{{x,ground(z)+.009,z},X,V{0,1,g}.unit(),V{0,-g,1}.unit()}*yaw(dir);
}
void crate(Mesh&m,V p,int seed){
 double sx=.878+.139*rand01(seed+108),sz=.93+.073*rand01(seed+110);
 auto l=m.local(yaw(.072*(rand01(seed+18)-.5),p)*Basis{{},X*sx,Y,Z*sz});
 C oak=tint(0xaf885d,.73+.32*rand01(seed+35));
 for(int s:{-1,1}){
  for(int i=0;i<5;i++){
   C shade=tint(oak,.91+.16*rand01(31*seed+i+s));
   m.box({0,.056+.112*i,s*.308},{.861,.109,.023},shade);
   m.box({.417*s,.056+.112*i,0},{.026,.109,.592},shade);
   m.box({0,s*.267+.28,.119*(i-2)},{.807,.024,.116},shade);
  }
  for(int a:{-1,1}){
   m.box({a*.378,.28,s*.34},{.089,.56,.043},oak);
   m.box({s*.457,.28,a*.255},{.054,.56,.087},oak);
   for(int j=0;j<4;j++)m.rod({a*.38,.045+j*.149,s*.36},{a*.38,.045+j*.149,s*.365},.006,iron,5,5);
  }
  int design=(seed+1)%5;
  int flip=design==1?-1:1;
  if(design<2)m.beam({-.34*flip,.042,s*.34},{.34*flip,.519,s*.34},.071,.035,oak);
  else if(design==2){
   for(double x:{-.144,.144})m.box({x,.28,s*.339},{.046,.561,.04},tint(oak,.88));
  }else{
   for(double y:{.043,.517})m.box({0,y,s*.339},{.686,.076,.04},tint(oak,.93));
   if(design==3){
    // Cloth shipping slip with irregular ink and two nail heads.
    m.box({.047,.27,s*.321},{.238,.121,.003},0xc3b193,10);
    for(int i=0;i<4;i++){
     double len=.07+.123*rand01(seed+i);
     m.box({-.045+len*.5,.305-i*.021,s*.324},{len,.004,.002},0x56432e,4);
    }
   }
  }
 }
}
void bale(Mesh&m,V p,int seed){
 auto l=m.local({p});
 C sack=tint(0xb49e7e,.83+.25*rand01(seed+47));
 m.surface(40,12,sack,10,[&](double u,double v){
  double a=tau*u,r=1-.09*pow(abs(2*v-1),5)+.022*sin(6*a+seed+v*4)+.017*sin(15*a-2*v);
  r+=.019*cos(v*34+4*sin(3*a+seed));
  auto shape=[&](double c){return copysign(pow(abs(c),.34)*r,c);};
  return V{.531*shape(cos(a)),.648*v,.332*shape(sin(a))};
 },true,true);
 for(double x:{-.337,0.,.337})m.cord({{x,.021,-.3},{x,.326,-.348},{x,.634,-.314},{x,.656,0},{x,.634,.314},{x,.326,.348},{x,.021,.3}},.012,0x665340);
}
void coil(Mesh&m,V base){
 auto l=m.local({base});
 m.sweep(216,.018,hemp,15,[](double u){
  double a=tau*8*u,r=.125+.304*u+.009*sin(a*3);
  return V{r*cos(a),.021+.004*cos(2*a),r*sin(a)};
 },8,Y);
 m.cord({{.429,.021,0},{.441,.023,.15},{.592,.018,.361},{.752,.016,.4},{.944,.014,.352}},.018);
}
void freight(Mesh&m){
 for(int i=0;i<20;i++){
  if(i==2||i==7||i==13||i==17)continue;
  double x=13.475+6.95*i+(i%2?1.34:-1.18)+.64*(rand01(i*22)-.5);
  auto l=m.local(slope(x,-71.35+1.041*rand01(11+i),.29*sin(i*7.81+3)));
  switch(i%4){
   case 0:case 3:
    for(int j=0;j<(i%2?5:2+i%3);j++){
     V p={(j%3-1)*.724+.35*(j/3),0,.656*(j/3)+.055*sin(i+j)};
     double size=(i%2?1.:.81+.23*rand01(i+j));
     auto rot=m.local(yaw(0,p,size));barrel(m,{},12*i+j);
    }
    if(i%2)barrel(m,{0,.86,.265},32+i);
    coil(m,{-1.35,0,.879});break;
   case 1:
    for(int j=0;j<(i==1?4:3+i%3);j++){
     V p={(j%3-1)*1.038+.35*(j/3),.561*(j/3),.082*sin(j+i)};
     auto rot=m.local(yaw(.156*sin(j*7.13+i),p));crate(m,{},7*i+j);
    }
    barrel(m,{.78,0,.898},157+i);break;
   default:
    bale(m,{},i);bale(m,{1.13,0,0},i*3);bale(m,{.47,.651,0},i*2);
    coil(m,{-.473,0,.928});break;
  }
 }
 // Low seats on the No.3 sidewalk. Tops sit 0.43 m above the landing.
 for(double x:{26.09,27.42}){
  m.box({x,11.618,-75.205},{.61,.301,.48},0x75553c);
  for(int j=-1;j<=1;j++)m.box({x,11.792,-75.205+j*.16},{.654,.051,.154},wood);
 }
 for(auto a:vector<V>{{-22,.14,-90},{-27,-.18,-99},{-54,.05,-103},{-53,.04,-116},{-92,.05,-73},
 {-4,.32,-47},{39,-.34,-68},{-44,.37,-28},{6,.27,-18},{-82,-.16,-31},{-118,-.15,-53},{-167,.17,-16},{-265,.08,-26},{106,.15,-48}}){
  auto l=m.local(slope(a.x,a.z,a.y));
  int seed=int(abs(a.x)*11);
  if(seed%5==0){
   for(int j=0;j<3;j++){
    auto l=m.local(yaw(.03*j,V{.34*j,0,.75*j}));
    bale(m,{},seed+j);
   }
   crate(m,{-1.179,0,.223},seed);
   continue;
  }
  for(int j=0;j<(seed%3?6:4);j++)barrel(m,{.714*(j%3)+.025*sin(seed+j),0,.712*(j/3)+.023*cos(seed+j)},seed+j);
  if(seed%3)for(int j=0;j<1+seed%2;j++)barrel(m,{.35+j*.698,.86,.29},seed+7+j);
  if(seed%2)for(int j=0;j<3;j++)crate(m,{-1.12,.561*(j/2),.81*(j%2)},seed+j);
  else bale(m,{-1.12,0,.45},seed);
  coil(m,{2.439,0,.2});
 }
}
