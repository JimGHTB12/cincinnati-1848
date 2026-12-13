#pragma once
#include "mesh.hpp"
// Upright oak casks, or rotate the complete assembly to fill a dunnage
// rack. Small differences in stave width, croze colour and hoop joining
// stay with each cask. A shared height retains sound bearing under a stack.
namespace cooper {
double belly(double v){
 return .269+.058*sin(pi*v)-.002*sin(3*pi*v);
}
void cask(Mesh&m,V base,int seed,bool onSide=false){
 double phase=tau*rand01(2031+seed);
 double breadth=.936+.093*rand01(4507+seed);
 auto l=m.local(yaw(rand01(seed)*tau,base)*Basis{{},X*breadth,Y,Z*breadth});
 C oak=tint(0x916340,.712+.531*rand01(15+seed));
 int staves=24+2*(seed%4);
 double shift=.0018+.0016*rand01(seed+37);
 auto cut=[&](int j){return tau*(j+.082*rand01(seed*164+(j%staves)))/staves;};
 auto r=[&](int j,double u,double v){
  double t=cut(j)+u*(cut(j+1)-cut(j));
  double height=belly(v)-.00136*abs(2*u-1)+.0013*rand01(j+seed*127);
  double c=cos(t),s=sin(t);
  return V{height*c,.858*v,height*s};
 };
 int kind=onSide?3:36;
 for(int j=0;j<staves;j++){
  C pigment=tint(oak,.893+.211*rand01(j+seed*67));
  int begin=m.faces.size();
  m.surface(3,11,pigment,kind,[&](double u,double v){return r(j,u,v);},false);
  for(int k=0;k<11;k++){
   double h=(.5+k)/11.,dirt=pow(1-h,4)*(.168+.19*rand01(j+seed*817));
   C c=tint(pigment,1.-dirt);
   for(int i=0;i<6;i++)m.colors[begin+6*k+i]={uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
  }
  // Chamfered, irregular stave end. A narrow shadow opens the joint.
  V a=r(j,.008,1),b=r(j,.996,1);
  m.patch(a,b,{b.x*.918,b.y-.003,b.z*.918},{a.x*.918,a.y-.003,a.z*.918},tint(pigment,1.079),3);
  m.patch({a.x*.918,a.y-.003,a.z*.918},{b.x*.918,b.y-.003,b.z*.918},
   {b.x*.918,.827,b.z*.918},{a.x*.918,.827,a.z*.918},tint(pigment,.77),kind);
  for(int k=0;k<4;k++){
   double v=rand01(seed*143+161*j+k)*.141;
   V p=r(j,rand01(seed*481+13*j+k),v);
   auto k0=m.local(yaw(atan2(p.z,p.x),p));
   m.patch({.002,0,-shift},{.002,.001-v*.467,-.5*shift},{.002,-.691*v,.002},{.003,.004,.002},tint(0x61452e,.759+.482*rand01(seed+j)),19);
  }
 }
 // Thin wrought bands with overlapped ends and rivets, oxidation running
 // down from the joint. No disks through the interior at band elevations.
 int n=staves*3;
 for(int h=0;h<6;h++){
  double v=array<double,6>{.042,.155,.303,.697,.845,.958}[h]+.008*(rand01(seed*331+h)-.5);
  double half=.014+.011*rand01(seed+71*h),join=phase+.336*sin(h+seed*.7);
  C metal=tint(0x493c32,.77+.41*rand01(seed+112*h));
  auto band=[&](double u,double t){
   double a=tau*u+join;
   double y=v+t*half+.0028*sin(a+h+phase);
   double outer=belly(y)+.0061;
   return V{outer*cos(a),.858*y,outer*sin(a)};
  };
  m.surface(n,2,metal,5,[&](double u,double t){return band(u,2*t-1);});
  for(int s:{-1,1}){
   m.surface(n,1,tint(metal,1.056),5,[&](double u,double t){
    V p=band(u,s);
    return V{p.x*(1-.025*t),p.y,p.z*(1-.025*t)};
   });
  }
  auto k=m.local(yaw(join,band(0,0)));
  m.box({.0017,0,0},{.004,.858*half*1.914,.065},metal,5);
  for(double z:{-.019,.018})m.rod({.003,0,z},{.006,0,z},.005,0x6d5340,5,7);
 }
 m.rod({0,.02,0},{0,.831,0},.254,tint(oak,.9),3,48);
 for(int i=-3;i<=3;i++){
  double z=(i+.335)*.066,x=sqrt(.247*.247-z*z);
  m.box({0,.8314,z},{2*x,.0018,.002},0x433123,3);
 }
 m.rod({0,.561,.31},{0,.561,.324},.028,0x664528,3,13);
 m.rod({.061,.831,-.126},{.061,.834,-.126},.02,0x6f492e,3,12);
}
}
void barrel(Mesh&m,V base,int seed,bool onSide=false){cooper::cask(m,base,seed,onSide);}
