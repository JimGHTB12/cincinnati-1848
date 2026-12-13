#pragma once
#include "people.hpp"
#include "hide.hpp"
#include "traces.hpp"
#include "reins.hpp"
#include "../hero_sculpt/hero.hpp"
#define LIVING_CITY_GROOM
#define LIVING_CITY_FETLOCK
#include "../uncanny_life/equine.hpp"
#undef LIVING_CITY_GROOM
#undef LIVING_CITY_FETLOCK
#include "distal.hpp"
#include "tail.hpp"
#include "farriery.hpp"
#include "../xpbd_cloth_equine/horse50.hpp"
#define FIFTY_MOUNT_08
#include "../xpbd_cloth_equine/coat50.hpp"
#undef FIFTY_MOUNT_08
struct Path{
 double t,d,speed;
 V hoof[4];
};
Path horsePath(double t,double d,double speed,int team,double grade){
 Path out{t,d,speed,{}};
 for(int i=0;i<4;i++){
  double p=fract(d/1.74+team*.137+(i%2)*.5+(i>=2?.25:0.));
  double swing=sat((p-.64)/.36),z=(i%2?1:-1)*(.18+.03*sin(pi*swing));
  out.hoof[i]={(i<2?.65:-.68)+speed*1.74*(.32-p+smooth(swing)),grade*z+speed*.169*pow(sin(pi*swing),2),z};
 }
 return out;
}
void horse(Mesh&m,Path path,int id,const V* hands){
 double t=path.t,d=path.d,speed=path.speed;
 double a=tau*(d/(id==2?1.51:1.74)+(id==1?.137:0));
 double seed=2.83*id;
 C fur=std::array<C,4>{0x583322,0x442b22,0xb5a790,0x77452b}[id];
 C mane=id==2?0x554b40:0x261c17;
 double bob=.017*sin(2*a+.1+.279*id)*speed+.006*sin(1.34*t+seed);
 const auto peak=[](double p,double at,double width){
  double u=abs(p-at)/width;return u<1?pow(cos(.5*pi*u),2):0.;
 };
 double sway=.025*speed*sin(a+.28);
 double paw=(id==2&&t>54.63&&t<55.67)?pow(sin(pi*(t-54.63)/1.04),2):0.;
 double lower=id==2?gestures::cue(t,53.61,58.36,1.743,1.638):0.;
 carter::Motion cue(id==2,t);
 V body{-.034*paw+.026*lower,bob-.018*lower+.016*paw,sway-.049*paw};
 body=body+cue.barrel(paw);
 hide::Limb pose[4];
 for(int i=0;i<4;i++){
  bool front=i<2;
  double s=i%2?1:-1;
  double phase=fract(a/tau+(i%2)*.5+(front?0.:.25));
  if(id!=2&&support::grid){
   V wp=m.root(path.hoof[i]);
   double base=m.root.o.y+(id<2?-.065:-.15)*path.hoof[i].z;
   path.hoof[i].y+=support::patch(wp.x,wp.z)-base;
  }
  double load=speed*peak(phase,.305,.32);
  double carpus=speed*peak(phase,.76,.152);
  double pastern=speed*peak(phase,.81,.162);
  double elbow=speed*peak(phase,.84,.146);
  double heel=speed*peak(phase,.738,.101);
  if(id==2&&i==1){
   carpus+=.987*paw;pastern+=.866*paw;elbow+=.747*paw;heel+=.832*paw;
  }
  V hoof=path.hoof[i],fetlock=hoof+V{-.048+.085*pastern,.214-.025*load+.033*pastern,0};
  // Scapular glide and elbow flex precede full protraction of the toe.
  double x=hoof.x-(front?.65:-.68);
  V joint=body+V{front?.502:-.509,front?.872:.975,s*.192};
  joint.x+=x*(front?.441:.342)+.064*elbow;
  joint.y-=.049*pow(x/.55,2);
  joint.y+=.024*elbow+(front?.009:.023)*speed*sin(tau*phase+1.5);
  if(id==2&&front){joint.x+=.052*paw*s-.044*cue.load;joint.y+=.046*cue.load*s+.048*paw-.029*cue.impact;}
  if(id==2&&i==1){
   // The loaded scapula glides back on the ribs. The anchored hoof
   // never follows the compression of the elbow and fetlock.
   joint=joint+V{-.031,-.047,.014}*cue.bear;
   fetlock.y-=.014*cue.bear;
  }
  V knee=hinge(joint,fetlock,front?.323:.431,front?.334:.389,front?X:X*(-1));
  knee.x+=carpus*(front?.058:-.037);
  knee.y+=.014*carpus;
  pose[i]={joint,knee,fetlock,hoof};
  // Break over the toe in the last part of stance and accept load at
  // the heels on landing. The nominal footfall and entry timing remain
  // the same as the shared support samples used for splashes and sound.
  double push=peak(phase,.66,.088)*speed;
  double settle=peak(phase>.5?phase-1.:phase,-.021,.083)*speed;
  double flex=-.427*heel+.082*elbow-(front?.176:.218)*push+(front?.119:.084)*settle;
  double pivot=flex<0?.089*(1.-smooth((phase-.633)/.093)):-.059;
  Basis sole=yaw(s*(front?.051:.078))*pitch(flex);
  sole.o=sole.i*(-pivot)+yaw(s*(front?.051:.078)).i*pivot;
  pose[i].sole=sole;
  auto leg=m.local(Basis{hoof}*sole);
  if(!fifty::collect)farriery::Foot(id,i,t).draw(m);
 }
 // Tail strands travel with a phase delay from the dock to the tips.
 if(!hero::fullHead)for(int j=0;j<134;j++){
  double r=rand01(j+27),v0=tau*rand01(j+12);
  double w=j<23?.014:.0018+.0034*r;
  m.sweep(20,w,tint(mane,.716+.57*r),23,[&](double v){
   double u=t*2.17+seed-3.1*v;
   double flick=.336*pow(.5+.5*sin(.85*t+seed),6)*sin(u);
   double curl=.014*sin(13*v+v0+1.2*sin(u));
   return body+V{-.892-.239*(1-exp(-6*v))-.077*sin(u)*v+.047*r*cos(v0)+curl-.103*abs(flick),
    1.493-(.981+.301*r)*pow(v,1.038)+.142*abs(flick)*v+.015*sin(4*v+v0),.065*sin(v0)*r+v*(.116*sin(u)+flick+.072*r*sin(v0)+curl)};
  },4,Z,.08);
 }
 double dip=pow(.5+.5*sin(.942*t+seed+.891),5);
 double nod=.09*speed*cos(2*a-.86+.611*id)+.046*sin(t*1.57+seed)+.013*cos(3.317*t+seed)-.081*dip;
 if(id==1)nod-=.173;
 nod-=.79*lower+.064*paw;
 nod+=.153*cue.load-.157*cue.spill+.122*cue.impact+.033*cue.recover-.047*cue.bear;
 if(id==3)nod-=.25*smooth((t-31.4)/1.47)*smooth((37.3-t)/1.57);
 double look=.081*sin(t*.73+seed)+.042*sin(1.8*t+seed)+.125*(id==3?1:0);
 look+=.092*cue.check-.152*cue.spill;
 Basis neck=yaw(look,body+V{.593,1.364-.033*cue.bear,0})*pitch(nod-(id==2?.14:0));
 if(fifty::collect){fifty::hair50(m.root,body,neck,pose,id,t,a,speed,*fifty::collect);return;}
 fifty::coatedHide(m,body,neck,pose,id,t);
 if(!hero::fullHead){
  auto l=m.local(neck);
  for(int j=0;j<164;j++){
   double v=j/163.,r=rand01(j+18);
   V b{-.181+.517*v,.153+.502*v+.049*sin(pi*v),.007};
   m.sweep(11,j%4?.002+.003*r:.012,tint(mane,.69+.61*r),23,[&](double u){
    return b+V{.075*u-.092*sin(pi*u)+u*.026*sin(t*4+v*7),.042*sin(pi*u)-(.103+.133*r)*u*u,.211*u*(1-.4*v)+.016*sin(4*u+12*r)*u};
   },4,X,.073);
  }
 }
 Basis headFrame=neck*yaw(look,{.454,.524,0})*pitch(.41+.33*nod+.832*lower+.025*sin(t*3.14+seed));
 // Round tail strands emitted by hair50.
 life28::finishHorse(m,body,neck,headFrame,pose,id,t,a,speed);
 if(!hero::fullHead){
  auto l=m.local(headFrame);
  m.loft({{-.487,.081,.081,.066},{-.468,.109,.1,.067},{-.399,.118,.103,.062},{-.317,.103,.086,.047},
   {-.214,.119,.092,.022},{-.118,.161,.116,-.003},{-.04,.181,.126,-.013},{.051,.159,.12,-.013},
   {.118,.113,.099,-.035},{.161,.064,.069,-.05}},fur,23,32);
  if(id==1||id==3){
   // Narrow irregular facial star, applied in head space.
   m.surface(6,13,id==1?0xb2a590:0x9a8271,10,[&](double u,double v){
    double z=(u-.5)*(.021+.038*sqrt(v)+.007*sin(v*17))+.006*sin(9*v);
    return V{.151+.022*sin(v*pi)-2*z*z,-.255+.314*v,z};
   },false);
  }
  m.oval({.066,-.428,0},{.113,.079,.104},tint(fur,.63),23,18);
  for(int s:{-1,1}){
   m.oval({.13,-.396,s*.078},{.032,.021,.016},0x281e1a);
   m.oval({.068,-.026,s*.11},{.038,.027,.02},tint(fur,.71));
   m.oval({.073,-.031,s*.119},{.024,.014,.014},0x1b1712);
   m.rod({.062,-.016,.128*s},{.097,-.022,.125*s},.004,tint(fur,.73),10);
   m.rod({.074,-.422,.106*s},{.152,-.428,.076*s},.004,tint(fur,.47),10);
   m.oval({.086,-.026,s*.121},{.005,.004,.004},0xbcad99,6,7);
   m.rod({.071,-.456,s*.091},{.151,-.463,s*.061},.006,mane);
   {auto ear=m.local(pitch(-.32+.22*sin(1.78*t+seed+s),{-.061,.103,.059*s}));
    m.loft({{0,.033,.029},{.056,.041,.03,0,.013*s},{.121,.028,.018,.014,.025*s},{.16,.006,.006,.033,.032*s}},fur,10,10);}
   m.cord({{-.107,.134,.064*s},{-.065,.069,.122*s},{.011,-.098,.126*s},{.047,-.315,.101*s},{.053,-.435,.104*s}},.014,leather,24);
   m.oval({-.026,-.048,.136*s},{.059,.058,.012},leather,24);
   m.rod({-.026,-.104,.136*s},{.014,-.086,.136*s},.005,brass,12);
   m.sweep(16,.005,brass,12,[&](double u){return V{.058+.036*cos(tau*u),-.422+.036*sin(tau*u),.123*s};},6,Z);
   m.oval({.055,-.432,.115*s},{.026,.026,.011},brass,12);
  }
  m.loft({{-.349,.115,.099,.054},{-.314,.113,.096,.046}},leather,24,22);
  m.loft({{.056,.171,.126,-.016},{.08,.157,.12,-.018}},leather,24,22);
 }
 fifty::Palette harnessSkin(body,neck,pose,id,t);
 auto fit=[&](V p){return harnessSkin(fifty::Influence(p));};
 for(int s:{-1,1}){
  V bit=headFrame({.055,-.432,s*.121}),delta=hands[(s+1)/2]-m.root.o;
  V hand{delta.dot(m.root.i),delta.dot(m.root.j),delta.dot(m.root.k)};
  tack08::Mark scope(m);
  tack08::Mount saddle(fit,body,s,id,t,a,speed);
  saddle.dress(m);
  tack08::Bridle bridle(headFrame,bit,s,t,cue.take-cue.spill);
  V roller=bridle.draw(m);
  carter::drivingLine(m,body,roller,hand,a,s,t,id,lower,cue,saddle);
  scope.fittings(m,body+Y*1.21+Z*(.21*s));
 }
}
