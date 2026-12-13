#pragma once
#include "sections08.hpp"
#include "ironwork.hpp"
namespace tack08 {
// Canonical convex sections, separately skinned by the same palette as
// the mount. Use the belt tangent rather than a fixed normal, particularly
// below the rib cage where the earlier lateral frame turned edge-on.
template<size_t N>struct Belt{
 array<V,N> p;
 V across;
 int side;
 template<class Warp>Belt(const array<V,N>& line,V axis,int s,const Warp& warp):across(axis.unit()),side(s){
  for(size_t i=0;i<N;i++)p[i]=warp(line[i]);
 }
 V operator()(double u)const{return saddler::through(p,u);}
 V normal(double u)const{return across.cross((*this)(u+.011)-(*this)(u-.011)).unit()*(-side);}
 V at(double u,double raise=0.)const{return (*this)(u)+normal(u)*raise;}
 V tangent(double u)const{return ((*this)(u+.01)-(*this)(u-.01)).unit();}
};
inline double arc(double a){return copysign(pow(abs(a),.511),a);}
template<class Section>void panel(Mesh&m,const Section& g,double width,double depth,C color,double stitch,int rows,int seed){
 auto at=[&](double a,double u){
  V outside=g.normal(u),w=g.tangent(u).cross(outside);
  double crown=sin(pi*u),edge=1.-.012*cos(9*u+seed)-.008*cos(31*u+.62*seed);
  double b=arc(cos(a)),z=arc(sin(a));
  double crease=.00084*exp(-pow((abs(b)-.798)/.044,2))*smooth(z);
  return g(u)+w*(.5*width*edge*b)+outside*(depth*.5*z+.0011*crown*(1.-b*b)-crease);
 };
 // A rectangular strip with rounded, darkly burnished edges, cut along
 // the underside. Width, seam and exterior folds move in the same basis.
 m.surface(16,rows,color,24,[&](double a,double u){return at(tau*a,u);});
 int j=0;
 for(int edge:{-1,1}){
  double a=edge>0?.925:pi-.925;
  auto lip=[&](double u){return at(a,u)+g.normal(u)*.00026;};
  if(width>.045)m.sweep(rows,.00081,0x815133,24,lip,5,X);
  int count=max(5,int(stitch));
  for(int k=0;k<count;k++){
   double w=rand01(seed*904+j++);
   if(w<.019)continue;
   double u=(k+.5)/count,d=(.346+.068*w)/count;
   V f=g.tangent(u).cross(g.normal(u))*.00053;
   V l=lip(u-d)+g.normal(u-d)*.00078,r=lip(u+d)+g.normal(u+d)*.00079;
   m.patch(l+f,r+f,r-f,l-f,tint(0xaa8251,.71+.31*w),22);
  }
 }
}
struct Mount {
 Belt<49> girth,collar;
 Belt<26> rump;
 Belt<25> back;
 V body;
 int s,id;
 double t,a,v;
 template<class Warp>Mount(const Warp& warp,V b,int side,int animal,double time,double theta,double speed):
 girth(sections08::girth[(side+1)/2],{1,-.069,0},side,warp),
 collar(sections08::collar[(side+1)/2],{1,.465,0},side,warp),
 rump(sections08::rump[(side+1)/2],{1,-.041,0},side,warp),
 back(sections08::breech[(side+1)/2],{.087,1,0},side,warp),
 body(b),s(side),id(animal),t(time),a(theta),v(speed){}
 V guide()const{return girth.at(.238,.028)+V{0,.067,.034*s};}
 V breast()const{return collar.at(.386,.077)+V{.023,.049,.027*s};}
 V rail(double u)const{
  double w=.89*u+.058;
  return collar.at(w,.038)+collar.across*(.037+.008*sin(pi*w));
 }
 void pad(Mesh&m)const{
  // Stuffed hame roll and welt. Compression follows the base of the
  // neck. No gap at the lower centreline between the two side sections.
  auto surface=[&](double ang,double u){
   V d=collar.normal(u),w=d.cross(collar.tangent(u))*s;
   double q=.065+.019*pow(sin(pi*u),2);
   double x=cos(ang),z=sin(ang);
   double press=.003*(.7+.3*sin(a+s))*v*smooth((u-.294)/.3)*smooth((.8-u)/.189);
   double depth=.048+.008*pow(sin(pi*u),2)-press;
   double piping=.0036*exp(-pow((z-.411)/.097,2));
   double corrugation=.00069*sin(u*126.+2*sin(ang*2.17)+.65*s)*smooth(-.42-x);
   return collar(u)+w*(x*(q+piping))+d*(z*(depth+piping+corrugation));
  };
  m.surface(32,76,id==2?0x453022:0x38251a,24,[&](double x,double u){return surface(tau*x,u);});
  for(double a:{.441,2.7,1.876}){
   m.sweep(76,a>1&&a<2?.0021:.0034,a>1&&a<2?0x6e4a31:0x322117,24,[&](double u){return surface(a,u);},7,X);
  }
  // Curved, tapering hame carried in the welt of the collar.
  m.surface(16,60,id%2?0x8c6537:0xa67d43,12,[&](double x,double u){
   double angle=tau*x;
   V d=collar.normal(.89*u+.058),w=collar.across;
   double thick=.0118+.0061*sin(pi*u)+.0022*exp(-pow((u-.552)/.12,2));
   return rail(u)+w*(thick*1.11*arc(cos(angle)))+d*(thick*.68*arc(sin(angle)));
  },true,true);
  for(double u:{.011,.182,.535,.811,.992}){
   V p=rail(u),n=collar.normal(.89*u+.058);
   m.rod(p-n*.014,p+n*.016,.006,0x84532c,12,11);
   m.oval(p+n*.016,{.0084,.0083,.0061},0xc7a470,12,15,8);
  }
  for(double u:{.067,.761,.913}){
   V n=collar.normal(u),p=collar(u),axis=collar.tangent(u);
   closed(m,[&](double a){
    return p+collar.across*(.082*cos(tau*a))+n*(.059*sin(tau*a));
   },axis,.0055,0x352319,24,36,8,1.46);
  }
 }
 void dress(Mesh&m)const{
  V out=Z*s;
  pad(m);
  panel(m,girth,.079,.021,0x392618,111,54,32+id);
  panel(m,rump,.044,.010,0x442e20,74,34,id+57);
  panel(m,back,.062,.013,0x3d261c,69,34,id+38);
  clasp(m,girth.at(.368,.012),girth.tangent(.368),girth.normal(.368),.071);
  clasp(m,rump.at(.738,.006),rump.tangent(.738),rump.normal(.738),.039);
  V tug=rail(.59),face=collar.normal(.58);
  m.rod(tug-face*.016,tug+face*.029,.025,0x896440,12,18);
  m.oval(tug+face*.028,{.026,.027,.014},0xad8751,12,22,10);
  loop(m,tug+face*.029-X*.023,X*.039,Y*.032,.0058,0x715339,36);
  double phase=.43+.53*sin(a+.413)*s;
  double lift=(.016+.013*v)*sin(2*a+1.01*s+.37*id)+.006*sin(3.63*t+id);
  auto trace=[&](double u){
   array<V,5> path={tug+face*.031-X*.041,girth.at(.537,.043),back.at(.807,.044),back.at(.473,.122)+V{-.146,-.092,0},V{-1.621,.782,.325*s}};
   return saddler::through(path,u)-Y*((.018*(1.-smooth(phase))+.022+lift)*sin(pi*u));
  };
  saddler::strap(m,trace,.048,out,48,.009,true,0x412b1e);
  clasp(m,trace(.143),trace(.157)-trace(.125),out,.046);
  // The breeching is anchored to a strap crossing the croup and a
  // separate lower holdback, without a floating side seam.
  auto tip=[&](double u){return mix(back.at(.794,.005),rump.at(.967,.009),u)+out*(.004*sin(pi*u));};
  saddler::strap(m,tip,.034,out,8,.006,false);
  auto hold=[&](double u){return mix(back(1),trace(.331),u)-Y*(.021*sin(pi*u));};
  saddler::strap(m,hold,.029,out,14);
  saddler::strap(m,[&](double u){
   array<V,5> path={rump.at(.215,.009),body+V{-.387,1.554,.133*s},girth.at(.126,.014),body+V{.236,1.531,.101*s},collar.at(.104,.018)};
   return saddler::through(path,u);
  },.032,Y,34);
 }
};
}
