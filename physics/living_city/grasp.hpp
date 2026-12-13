#pragma once
// Loaded grasp on the single-wheel handbarrow. Coordinates are measured
// in the orthonormal frame of each leather-covered stave. The cylinder
// sets the inner surface of the pads and the direction across the palm.
namespace grip37 {
constexpr double radius=.0297;
inline Basis barrel(const Basis& cart,V p,int s){
 V axis=cart.vec({.118,-.013,-.006*s}).unit();
 V up=(Y-axis*axis.y).unit();
 return {cart(p+V{.002,-.0005,0}),axis,up,axis.cross(up)};
}
inline V radial(double phi,int s){return {0,cos(phi),s*sin(phi)};}
inline V wrist(int s){return X*(-.047)+radial(-.272,s)*.079;}
inline Basis reach(Basis bar,V loose,int s,double grip){
 double u=smooth(grip/.879),rise=.033*sin(pi*u);
 V free=loose-bar.vec(wrist(s));
 // Bring the palm over the stave before closing the distal phalanges.
 // A small delayed rise lets the underside of the grip clear the thumb.
 bar.o=mix(free,bar.o,u)+bar.j*(rise+.019*(1.-u));
 return bar;
}
inline void hand(Mesh&m,int s,C c,double t,double grip,double load){
 int first=m.verts.size();
 double close=smooth((grip-.495)/.489),open=1.-close;
 double squeeze=.00018*load*(1.+.29*sin(3.379*t+.709*s));
 auto palm=[&](double u,double v){
  double a=tau*u,b=smooth(v),side=sin(a);
  double along=-.047+.048*b+.006*sin(pi*v);
  double phi=-.272+.973*b-.099*sin(pi*v);
  double width=.027+.017*smooth(v/.54)+.0039*gaussian((v-.612)/.241)-.0041*pow(v,5);
  double pad=.0194+.0031*sin(pi*v)-.006*pow(v,3);
  double r=radius+pad+.03*(1.-smooth(v/.71))+.004*open*v-squeeze;
  double veins=.0014*cos(5.7*pi*(cos(a)+.15*sin(pi*v))+.52)*pow(max(0.,side),2)*v;
  double scallop=.0016*sin(4*pi*cos(a)+.782)*smooth((v-.79)/.18);
  return X*(along+width*cos(a))+radial(phi+scallop*14.,s)*(r+side*pad+veins);
 };
 m.surface(24,17,c,14,palm,true,true);
 for(int j=0;j<5;j++){
  bool thumb=j==4;
  double width=thumb?.0122:j==1?.0101:.0098-.00033*j;
  double power=thumb?1.06:1.+.041*(j-1);
  double carry=smooth((grip-.382-.035*(j%4))/.494);
  double start=thumb?-.038:.544+.054*j;
  double finish=thumb?-2.144:array<double,4>{2.643,2.833,2.714,2.439}[j];
  auto shape=[&](double v){
   double angle=start+(finish-start)*v;
   // Three extensor knuckles; supple pads flatten slightly under load.
   double knuckle=.081*gaussian((v-.313)/.084)+.052*gaussian((v-.615)/.087);
   double pad=width*(1.-.174*v+knuckle)*sqrt(1.-.925*pow(v,19));
   double ph=thumb?(v-.56)*pi:pi*(v-.52);
   double joint=.0012*pow(sin(ph*3.09),2)*sin(pi*v);
   double radius0=radius+pad+.00009+joint-squeeze*power;
   double x=thumb?.017+.028*sin(2.715*v):(.0308-.02025*j)+.00147*sin(2.31*v+.642*j);
   V p=radial(angle,s)*radius0+X*x;
   // Before contact the fingers drape down either side. Interpolate
   // in polar space at fixed or greater clearance, never through wood.
   double relax=(1.-carry)*sin(pi*.71*v);
   double straight=thumb?-.552-v:-.03+1.849*v;
   angle+=relax*(straight-angle);
   double free=.0071+.021*v+.017*v*v;
   p=radial(angle,s)*(radius0+relax*free)+X*x;
   if(thumb)p.x+=.0027*(1.-carry);
   return array<double,5>{p.x,p.y,p.z,pad,angle};
  };
  auto finger=[&](double u,double v){
   auto h=shape(v);
   double a=tau*u*(thumb?-s:s);
   V p{h[0],h[1],h[2]};
   return p+X*(h[3]*sin(a))+radial(h[4],s)*(h[3]*cos(a));
  };
  m.surface(8,12,tint(c,.956+.011*j),14,finger,true,true);
  m.surface(3,3,tint(c,1.164),14,[&](double u,double v){
   double k=.752+.183*v;
   auto zone=shape(k);
   double a=zone[4];
   return V{zone[0]+(u-.5)*width*1.096,zone[1],zone[2]}
        +radial(a,s)*(zone[3]*(1.037-.211*pow(2*u-1,2)));
  },false);
 }
 m.imprint(first,16,X,Y);
}
}
