#pragma once
#include "mesh.hpp"
// Local +Y runs from wrist toward the middle knuckle, +X toward the thumb.
// The palm faces the sagittal plane. Profiles taper through the tendon at
// the wrist, metacarpals, flexed interphalangeal joints and distal pads.
namespace handwork {
inline V digitArc(const array<V,5>& p,double u){
 double a=sat(u)*4;
 int i=min(3,int(a));a-=i;
 auto f=[&](double V::*x){return spline(p[max(0,i-1)].*x,p[i].*x,p[i+1].*x,p[min(4,i+2)].*x,a);};
 return {f(&V::x),f(&V::y),f(&V::z)};
}
void forearm(Mesh&m,V cuff,V wrist,C skin,double s,double seed){
 auto l=m.local(vertical(cuff,wrist-cuff));
 double len=(wrist-cuff).length();
 m.surface(20,19,skin,14,[&](double u,double v){
  double a=tau*u;
  double r=.029+.018*(1.-smooth((v-.16)/.76))+.0031*gaussian((v-.292)/.213)
   +.0021*gaussian((v-.871)/.043)*sin(a)*sin(a)
   +.00135*sin(3*a+2*v+seed)+.0013*cos(6*a-.76*v);
  double flex=.0026*bump((cos(a)-.37)/.19,(v-.53)/.396);
  return V{(r+flex)*cos(a)-.005*sin(pi*v),-.019+v*(len+.029),s*.004*sin(pi*v)+(.82*r+flex)*sin(a)};
 },true,true);
}
void draw(Mesh&m,int id,int s,C skin,double t,double q,double hold,double point){
 int first=m.verts.size();
 C warm=tint(skin,.937),pale=tint(skin,1.084);
 m.surface(24,17,skin,14,[&](double u,double v){
  double a=tau*u,x=cos(a),z=sin(a);
  constexpr Ring shape[]={{-.021,.023,.019},{.004,.029,.018},{.023,.035,.019,.003},
   {.042,.043,.021,.002},{.074,.045,.018},{.083,.043,.017},{.091,.038,.011}};
  double y=-.021+.112*v;
  auto k=section(shape,y);
  double back=max(0.,s*z),thumb=gaussian((x-.54)/.451);
  double tendon=.0016*pow(back,3)*sin(4.31*x*pi+v)*sin(pi*v);
  return V{k.x+x*k.rx,y-.005*(1.-x)*v*v,
           k.rz*z+s*(tendon-.0034*thumb*sin(pi*v)-.007*hold*v*v)};
 },true,true);
 auto digit=[&](array<V,5> p,double width,bool thumb){
  m.surface(8,12,warm,14,[&](double u,double v){
   V tip=digitArc(p,v),d=(digitArc(p,sat(v+.011))-digitArc(p,sat(v-.011))).unit();
   V x=(X-d*d.x).unit(),z=x.cross(d);
   double a=tau*u;
   double radius=(1.-.32*v+.088*gaussian((v-.524)/.103)+.078*gaussian((v-.766)/.061))*width;
   radius*=sqrt(1.-.942*pow(v,24));
   return tip+x*(radius*cos(a))+z*(radius*1.087*sin(a));
  },true,true);
  // Thin nail plate tangent to the last phalanx.
  auto nail=[&](double u,double v){
   double f=.79+.154*v;
   V tip=digitArc(p,f),d=(digitArc(p,f+.004)-digitArc(p,f-.004)).unit();
   V x=(X-d*d.x).unit(),z=x.cross(d);
   return tip+x*(width*(u-.5)*1.04)+z*(s*width*(.839-.231*pow(2*u-1,2)));
  };
  m.surface(3,3,pale,14,nail,false);
 };
 for(int j=0;j<4;j++){
  double x=(1.5-j)*.0207;
  // The outside fingers peel away before the loaded pair.
  double localHold=hold;
  if(id==28&&s>0){
   double begin=19.591+.0072*(3-j);
   localHold=1.-.929*smooth((t-begin)/.081)*smooth((21.788-t)/.388);
  }
  double flex=localHold*(.88+.038*j)+(1-localHold)*(.183+.045*j+.04*sin(1.13*t+q+j));
  if(j==0)flex*=1.-point;
  double len=array<double,4>{.082,.089,.08,.067}[j];
  V root{x,.072-(j==3?.009:0),s*(.001-.006*hold)};
  array<V,5> p;p[0]=root;
  for(int b=0;b<4;b++){
   double alpha=flex*array<double,4>{.201,1.01,2.139,3.132}[b];
   V dir{.037*x/.021*(1-localHold),cos(alpha),-s*sin(alpha)};
   p[b+1]=p[b]+dir*(len*array<double,4>{.312,.289,.247,.152}[b]);
  }
  digit(p,.0108-.00048*j,false);
 }
 V thumb{.038,.043,-.011*s};
 V tip={.044-.036*hold,.088+.007*hold,-s*(.029+.021*hold)};
 digit({V{.012,.029,-s*.011},thumb,{.053-.007*hold,.055,-s*.025},
   {.056-.025*hold,.072,-s*(.029+.022*hold)},tip},.0138,true);
 m.imprint(first,16,X,Y);
}
}
