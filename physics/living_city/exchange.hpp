#pragma once
#include "mesh.hpp"
// The print is carried out of the frame by the receiver. A single local
// metric chart owns all three contact points and the folded rag paper.
// Positive local Y on a hand runs from wrist to middle knuckle.
namespace exchange08 {
struct Sheet {
 static constexpr double width=.442,height=.326;
 double t,present,pass,take,turn,hang;
 V centre,across,up,normal;
 explicit Sheet(double time):t(time) {
  present=smooth((t-31.86)/1.051);
  pass=smooth((t-34.28)/1.025);
  take=smooth((t-35.752)/.923);
  turn=smooth((t-36.184)/.991);
  hang=smooth((t-37.318)/.789);
  // While both people are holding the page it cannot glide independently
  // of the two hands. Its small vertical bob is shared by both touch sites.
  double theta=-.087+.172*present+.711*pass+.26*take+.72*turn+.028*sin(t*1.207);
  double rake=.86-.37*present-.363*pass-.337*take+.29*turn+.032*sin(2.3*t);
  double roll=.06-.078*pass-.071*take-.386*turn-.103*hang+.04*sin(2.761*t);
  V right{sin(theta),0,cos(theta)},fore{cos(theta),0,-sin(theta)};
  V lift=Y*cos(rake)-fore*sin(rake);
  across=right*cos(roll)+lift*sin(roll);
  up=lift*cos(roll)-right*sin(roll);
  normal=across.cross(up);
  V start{16.032,11.137,-65.411},offered{16.207,11.199,-65.389};
  V passing{16.295,11.183,-65.389},received{16.568,11.107,-65.379};
  V inspect{16.645,11.129,-65.369},lowered{16.661,10.932,-65.257};
  centre=mix(mix(mix(mix(mix(start,offered,present),passing,pass),received,take),inspect,turn),lowered,hang);
  centre=centre+V{.008*sin(.967*t),.012*sin(2.13*t)+.006*cos(4.29*t),.009*sin(1.18*t)};
  // One hand takes the whole weight. The carrying wrist dips and
  // steadies while the second man withdraws his lower hand.
  double u=max(0.,t-35.408);
  centre.y-=.021*smooth(u/.347)+.039*sin(13.4*u)*exp(-4.82*u)*smooth(u/.094);
 }
 double attach(int id,int s)const{
  if(id==4)return s<0?1.-smooth((t-35.72)/.496):1.-smooth((t-35.382)/.471);
  return id==5&&s<0?smooth((t-34.643)/.61):0.;
 }
 double pressure(int id,int s)const{
  if(id==4)return 1.-smooth((t-(s<0?35.607:35.283))/.162);
  return smooth((t-35.139)/.18);
 }
 V point(double u,double v)const{
  double x=(u-.5)*width,y=(v-.5)*height;
  // Pre-existing central fold and a smaller dog-eared corner. Wrinkles
  // radiate from the gripping edge, the lower free panel bows in wind.
  double ridge=.0044*exp(-abs(x)*102.)-.023*sqrt(x*x+.00012);
  double dog=max(0.,u+.89*v-1.745);
  double curl=(.007+.013*take)*sin(pi*u)*(.87-v)*cos(.98*t+1.6*u);
  double free=(.0007+.0024*v)*sin(14.13*u+2.8*t+3.41*v)*sin(pi*.87*v);
  double clench=.0023*exp(-8.45*u)*sin(17.8*v+7*u)
                +.0021*exp(-9.85*(1-u))*cos(18*v-13.*u);
  // An inextensible arc around the crease through the receiver's
  // thumb. Integrate the tangent instead of displacing a flat patch.
  // Before release the two top contacts restrict the span, while the
  // dropped corner can already swing out of the plane of the page.
  double d=(u-.967)*width,b=(v-.664)*height;
  double lower=smooth((t-35.373)/.266);
  double age=max(0.,t-35.686-.072*(1.-u));
  double loosen=smooth(age/.347);
  double mode=sin(13.54*age)*exp(-3.47*age)*smooth(age/.128);
  double drop=(.424*loosen-.172*mode)*(.91+.09*(1.-v));
  double k=.62+.36*cos(5.2*t-v)+.82*lower*(1-v)+1.17*loosen+.91*mode;
  double phi=k*d;
  double dx=d*(1.-phi*phi*(1./6.-phi*phi*(1./120.-phi*phi/5040.)));
  double dz=d*phi*(.5-phi*phi*(1./24.-phi*phi/720.));
  double edge=lower*smooth((.52-v)/.48);
  double dy=b+.022*edge*edge;
  dx+=.012*edge*sin(6.*u+4.81*t);
  dz+=.054*edge+.0076*sin(pi*u)*cos(9.27*t+3.*u-4.*v);
  return centre+across*((.967-.5)*width+dx*cos(drop)-dy*sin(drop)-.0023*dog)
     +up*((.664-.5)*height+dy*cos(drop)+dx*sin(drop))
     +normal*(ridge+curl+free+clench+dog*.117+dz);
 }
 V contact(int id,int s)const{
  if(id==5)return point(.967,.664);
  return s<0?point(.034,.554):point(.65,.072);
 }
 // An opposition pinch, not the gripping bar used for the handles. Keep
 // the authored kinematic socket valid for both tracked and shaded hands.
 Basis hand(const Basis& chest,int id,int s,double scale)const{
  V origin=contact(id,s);
  V axis;
  if(id==5)axis=(across*(-1.)+up*.155+normal*.32).unit();
  else if(s<0)axis=(across+up*.123-normal*.44).unit();
  else axis=(up*(-.212)+across*.67-normal*.71).unit();
  V k=normal*(id==5?-1.:1.)*s;
  V i=axis.cross(k).unit();k=i.cross(axis);
  auto unit=[&](V d){return porter::toLocal(chest,chest.o+d*scale);};
  Basis a{{},unit(i),unit(axis),unit(k)};
  a.o=porter::toLocal(chest,origin)-a.vec({.003,.098,-.028*s});
  return a;
 }
};
inline Basis orient(Basis natural,Basis pinned,V wrist,double u){
 if(u<=0)return natural;
 if(u>=1)return pinned;
 // A shortest-arc geodesic in SO(3) avoids a rolling or shrinking palm
 // while the thumb disengages from the paper. Compute in natural axes.
 V a{natural.j.dot(pinned.k)-natural.k.dot(pinned.j),
     natural.k.dot(pinned.i)-natural.i.dot(pinned.k),
     natural.i.dot(pinned.j)-natural.j.dot(pinned.i)};
 double c=.5*(natural.i.dot(pinned.i)+natural.j.dot(pinned.j)+natural.k.dot(pinned.k)-1.);
 double angle=u*acos(clamp(c,-1.,1.));
 if(a.length()<1e-8)return {wrist,pinned.i,pinned.j,pinned.k};
 a=natural.vec(a.unit())*(-1.);
 auto turn=[&](V v){return v*cos(angle)+a.cross(v)*sin(angle)+a*(a.dot(v)*(1-cos(angle)));};
 return {wrist,turn(natural.i),turn(natural.j),turn(natural.k)};
}
inline void draw(Mesh&m,double t){
 Sheet s(t);
 auto paper=[&](double u,double v){return s.point(u,v);};
 m.surface(46,30,0xcfc3aa,0,paper,false);
 // Broken columns at the scale of print. No legible invented headline.
 auto ink=[&](double u,double v,double w,double h,C color){
  for(int j=0;j<6;j++){
   double a=u+j*w/6.,b=a+w/6.;
   V q=(paper(b,v)-paper(a,v)).cross(paper(a,v+h)-paper(a,v)).unit()*.00023;
   m.patch(paper(a,v)+q,paper(b,v)+q,paper(b,v+h)+q,paper(a,v+h)+q,color,0);
  }
 };
 for(int i=0;i<4;i++){
  double x=.051+.232*i;
  for(int j=0;j<28;j++){
   double w=.184+.019*rand01(i*37+j);
   if((j+i*2)%9==0)w*=.64;
   ink(x,.105+.026*j,w,j%9==1?.009:.0058,j%9==1?0x605545:0x8d816f);
  }
  ink(x,.846,.192,.008,0x645744);
  ink(x+.012,.87,.173,.029,0x635947);
 }
}
}
