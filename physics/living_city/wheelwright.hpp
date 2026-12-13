#pragma once
#include "mesh.hpp"
#include "wheel_wear.hpp"

// All wear, embedded loam, nails and mineral streaks are attached to the
// wooden wheel's rotating coordinate frame. The centre never deforms.
namespace wheelwright {
struct Profile{double z,r;};
template<size_t N>void turned(Mesh&m,const Profile(&p)[N],C c,int mat,int steps,int seed){
 int start=int(m.verts.size()),stride=steps+(mat==25);
 double dist=0.;
 for(int i=0;i<int(N);++i){
  auto section=p[i];
  if(i)dist+=hypot(p[i].z-p[i-1].z,p[i].r-p[i-1].r);
  for(int j=0;j<stride;j++){
   double a=tau*j/steps;
   int index=m.point({section.r*sin(a),section.r*cos(a),section.z});
   // The grain in the bent ash follows the arc. Spindle grain runs
   // along the nave, across the shorter side of the turned section.
   if(mat==25&&m.binding()){
    double circumference=a*p[0].r;
    double shift=rand01(seed+304)*.692;
    if(p[0].r>.18)m.rest(index,32.+circumference+shift,dist);
    else m.rest(index,32.+dist+shift,circumference);
   }
  }
 }
 if(mat==25)m.seam(start,stride,int(N));
 for(int i=0;i<int(N)-1;i++)for(int j=0;j<steps;j++){
  int a=start+i*stride+j,b=start+i*stride+(j+1)%stride;
  double smudge=.931+.09*rand01(seed+(j/3)*3)+.038*rand01(seed+j+43*i);
  m.quad(a,a+stride,b+stride,b,tint(c,smudge),mat);
 }
}
// Stored wheels on the apron retain the previously measured rack,
 // spoke topology and static freight chart. These are never animated.
 void rackSpoke(Mesh&m,int seed,double r,C wood,int kind,double side,double width){
 // Thick oval shoulder into the mortise, narrowing from the hub towards
 // the felloe. The slight dish puts the tire inboard of the nave.
 int first=int(m.faces.size());
 Ring rows[]={{.052,.028,.022},{.097,.032,.023},{.118,.027,.022},{.138,.024,.02},
              {.126+(r-.18)*.312,.021,.017},{r-.104,.016,.013},{r-.066,.017,.014},{r-.04,.015,.013}};
 m.surface(9,7,wood,kind,[&](double u,double v){
  Ring a=rows[lround(v*7)];
  return V{width*a.rx*cos(tau*u),a.y,width*a.rz*sin(tau*u)+.029*side*(1-a.y/r)};
 });
 for(int j=0;j<7;j++)for(int i=0;i<9;i++){
  C c=tint(wood,1.07-.105*rand01(seed+41*i)-.14*rand01(seed+i+j)+.074*j/6.);
  if(rand01(seed+373*i+93*j)<.038)c=0x765438;
  RGB rgb{uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
  m.colors[first+18*j+2*i]=m.colors[first+18*j+2*i+1]=rgb;
 }
}
void spoke(Mesh&m,int seed,double r,C wood,int kind,double side,double width){
 // Thick oval shoulder into the mortise, narrowing from the hub towards
 // the felloe. The slight dish puts the tire inboard of the nave.
 int first=int(m.faces.size());
 Ring rows[]={{.052,.028,.022},{.097,.032,.023},{.118,.027,.022},{.138,.024,.02},
              {.126+(r-.18)*.312,.021,.017},{r-.104,.016,.013},{r-.066,.017,.014},{r-.04,.015,.013}};
 constexpr int segments=18,bands=18;
 int start=m.verts.size();
 double grain=rand01(seed+401),deflect=(grain-.5)*.0036;
 m.surface(segments,bands,wood,kind,[&](double u,double v){
  double y=.052+v*(r-.092);
  // Concentrate cuts around the hub mortise and at the outer shoulder.
  y=.052+(r-.092)*(.79*v-.105*cos(pi*v)+.105);
  int i=0;
  while(i<6&&y>rows[i+1].y)i++;
  double t=(y-rows[i].y)/(rows[i+1].y-rows[i].y);
  auto span=[&](double Ring::*member){
   double x0=rows[i].*member,x1=rows[i+1].*member;
   auto slope=[&](int j){
    if(!j||j==7)return 0.;
    return (rows[j+1].*member-rows[j-1].*member)/(rows[j+1].y-rows[j-1].y);
   };
   return x0+(x1-x0)*smooth(t)+(rows[i+1].y-rows[i].y)*t*(1-t)*
     ((1-t)*slope(i)-t*slope(i+1));
  };
  double a=tau*u+.073*grain*sin(pi*v);
  double w=width*(1+.016*sin(3*a+7*grain+2*v)+.007*cos(7*a+3*grain+v));
  return V{w*span(&Ring::rx)*cos(a)+deflect*sin(pi*v),y,w*span(&Ring::rz)*sin(a)+.029*side*(1-y/r)};
 });
 if(kind==25)m.chart(start,segments+1,bands+1,32.+.764*grain,.117*rand01(seed+78));
 for(int j=0;j<bands;j++)for(int i=0;i<segments;i++){
  double v=(j+.5)/bands;
  C c=tint(wood,1.036-.092*rand01(seed+41*i)-.074*rand01(seed+i+j/4)+.097*v);
  if(rand01(seed+373*i+93*(j/2))<.018&&v>.64)c=0x67472f;
  RGB rgb{uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
  int f=first+2*(segments*j+i);
  m.colors[f]=m.colors[f+1]=rgb;
 }
}
void mud(Mesh&m,int seed,double r,double halfWidth,double side,bool commercial){
 int count=commercial?144:86;
 for(int j=0;j<count;j++){
  int key=seed+j*217;
  double u=rand01(key),v=rand01(key+73),w=rand01(key+41);
  double a=tau*u;
  double drop=.011+.048*v;
  double sx=.004+.014*w*w,sy=.002+.009*rand01(key+34);
  if(j%7==1){drop=.002+.006*v;sx*=1.75;}
  V p{0,r-drop,side*(halfWidth-(j%7==1?-.004:0))};
  auto l=m.local(pitch(a));
  // Irregular splats, including a dragged tail pointing along the rim.
  V edge=p+V{sx*(.96+.41*v),sy*.32,0};
  V peak=p+Z*(side*(.0011+.0043*w));
  C c=tint(commercial?0x846244:0x836650,.81+.31*rand01(key+9));
  int i=m.point(peak);
  for(V q:{edge,p+V{.29*sx,sy,.0001},p+V{-sx,sy*.54,0},p+V{-.54*sx,-sy*.65,0},p+V{sx*.63,-sy,0}})m.point(q);
  for(int k=1;k<=5;k++)m.tri(i,i+k,i+k%5+1,c,19);
 }
}
}
void wheel(Mesh&m,V origin,double r,double travel,C paint,bool coach=false,bool parked=false){
 auto axle=m.local(pitch(-travel/r,origin));
 int sides=r>.61?14:12;
 double s=origin.z>0?1:-1;
 int seed=int(r*3917)+int(s*234);
 int mat=coach?25:3;
 C spoke=coach?0x483327:paint;
 double w=coach?.025:.032;
 for(int j=0;j<sides;j++){
  auto orient=m.local(pitch(tau*j/sides));
  (parked?wheelwright::rackSpoke:wheelwright::spoke)(m,seed+13*j,r,tint(spoke,.859+.222*rand01(j+seed)),mat,s,coach?.928:1.056);
 }
 const wheelwright::Profile felloe[]={{-w+.005,r-.065},{-w,r-.061},{-w,r-.019},{-w+.003,r-.014},
               {w-.003,r-.014},{w,r-.019},{w,r-.061},{w-.005,r-.065},{-w+.005,r-.065}};
 const wheelwright::Profile tire[]={{-w-.004,r-.016},{-w-.006,r-.009},{-w-.005,r-.003},
             {-w,r},{w,r},{w+.005,r-.003},{w+.006,r-.009},{w+.004,r-.016},{-w-.004,r-.016}};
 int count=sides*(coach?14:7);
 wheelwright::Wet wet(r,travel,s);
 int section=m.faces.size();
 wheelwright::turned(m,felloe,tint(paint,1.08),mat,count,seed);
 if(coach)wheelwright::friction(m,section,felloe,9,count,seed,wet,false);
 section=m.faces.size();
 wheelwright::turned(m,tire,0x4e4941,5,count,seed+52);
 if(coach){
  wheelwright::friction(m,section,tire,9,count,seed+52,wet,true);
  wheelwright::residue(m,r,w,s,seed,wet);
 }
 // Iron pins and the dark butt joints between bent segments of the felloe.
 for(int j=0;j<sides/2;j++){
  auto angle=m.local(pitch((2*j+.51)*tau/sides));
  m.box({0,r-.039,0},{.0028,.044,2*w+.0017},0x34261f,5);
  m.rod({.031,r-.035,s*(w-.002)},{.031,r-.035,s*(w+.004)},.0055,0x493d2d,5,7);
 }
 const wheelwright::Profile nave[]={{-.15,.046},{-.125,.077},{-.096,.081},{-.076,.081},{-.061,.094},
    {-.031,.103},{.033,.103},{.078,.093},{.101,.082},{.124,.074},{.137,.068},{.145,.045}};
 wheelwright::turned(m,nave,tint(paint,1.182),mat,coach?52:26,seed+69);
 for(int side:{-1,1}){
  double a=side*.099;
  m.rod({0,0,a-.012},{0,0,a+.012},.086,0x43382e,5,24);
 }
 m.rod({0,0,-.152},{0,0,.152},.056,0x403833,5,24);
 if(coach){
  wheelwright::boss(m,s,seed);
  // The dust bands turn with the nave. The fixed spindle and linchpin
  // stay with the axle as the thrust face slides against them.
  auto fixed=m.local(pitch(travel/r));
  V hub=Z*(.185*s);
  V d=V{.277,.961,0}.unit();
  m.rod(hub-Z*(.009*s),hub+Z*(.004*s),.032,0x5c4934,5,6,.0289);
  m.rod(hub+Z*(.004*s),hub+Z*(.009*s),.018,0x4a3927,5,12,.0159);
  m.rod(hub+Z*(.01*s)-d*.031,hub+Z*(.01*s)+d*.025,.0041,0x42392b,5,10,.0032);
  m.oval(hub+Z*(.011*s)+d*.027,{.008,.0064,.006},0x5a4830,5,10,5);
 }

 else{
 m.rod({0,0,.139*s},{0,0,.161*s},.043,0x795739,12,8);
 m.rod({0,0,.161*s},{0,0,.167*s},.032,0x9b734b,12,20);
 m.rod({0,0,.167*s},{0,0,.181*s},.015,iron,5,6);
 }
 wheelwright::mud(m,seed,r,w,s,!coach);
}
