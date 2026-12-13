#pragma once
#include "mesh.hpp"
// Coordinates are local to the support sample. The bottom of the iron shoe
// is y=0 even when the toe flexes and the pastern rotates above it.
namespace farriery {
struct Foot {
 int id,index,key;
 bool front;
 double rx,rz,seed,damp;
 C horn,fringe;
 explicit Foot(int horse,int leg,double t): id(horse),index(leg),key(leg*61+horse*197),front(leg<2){
  seed=tau*rand01(key+3);
  rx=(front?.084:.081)*(.972+.042*rand01(key+29));
  rz=(front?.073:.066)*(.991+.058*rand01(key+14));
  double contact=leg==0?40.241666667:41.2;
  double exit=leg==0?41.170833333:42.275;
  damp=horse==2?smooth((t-2.6)*.46):horse==0&&!(leg%2)?smooth((t-contact)/.053)*exp(-.261*max(t-exit,0.)):0.;
  horn=horse==2?0x887863:horse==0&&leg==2?0x635347:0x554b42;
  fringe=horse==2?0x9b8a70:0x37291f;
 }
 V wall(double a,double v)const{
  double c=cos(a),s=sin(a);
  // The heel is lower than the toe, with an open cleft at the bulbs.
  double heel=smooth((-c-.44)/.56);
  double x=.007+rx*c+.0035*cos(2*a+seed)*s*s;
  double z=rz*s*(1.-.064*c+.055*(front?1:-1)*c*c);
  double f=.5+.5*c;
  x+=.009*heel*exp(-42*s*s);
  double grade=.089+.012*f-.038*heel+.00167*sin(5*a+seed);
  double y=.0092+grade*v+.00128*sin(3*a+seed)*v;
  // Individual tubules run from coronet to ground. Growth rings curve
  // around the quarter. Both change the silhouette as well as the pigment.
  double ridge=.00022*sin(22*a+.81*v+seed)+.00010*cos(39*a+v*2.-seed)
           +.00012*sin(42*v+sin(a*4+seed)*.54)+.00035*sin(10*a+seed+v);
  x+=ridge*c-v*(.027+.031*c)+.0027*v*v;
  z+=(ridge-.014*v)*s;
  return {x,y,z};
 }
 C stain(double a,double v)const{
  double lam=.022*sin(a*19+seed+.61*v)+.017*cos(33*a-.95*v)+.029*sin(6*a+v+seed);
  double ring=.009*cos(42*v+sin(4*a+seed)*.54)+.018*sin(19*v+sin(a*2+seed));
  C c=tint(horn,.99+lam+ring+.197*v);
  double groove=hero::field({cos(a)*4.8,v*1.67,sin(a)*4.8},key+247);
  double wear=hero::field({12*cos(a),v*6.,12*sin(a)},key+51);
  double mud=.069+.042*cos(8*a+seed)+.029*sin(17*a+seed)+damp*.215
             +.161*groove+.112*wear+.148*rand01(key*11+2);
  c=tint(c,.799+.143*rand01(89+key)+.121*wear+.081*groove);
  c=hero::blendDye(c,0x453723,.17*smooth((groove-.37)*4.));
  c=hero::blendDye(c,0x463320,smooth((mud+.145-v)/.208)*(.392+.49*groove));
  c=hero::blendDye(c,0x88735d,smooth((v-.831)/.165)*.18);
  return tint(c,(1-.274*damp*smooth((mud+.242-v)/.211)));
 }
 // The periople runs into a folded lower pastern in a single, continuous
 // ring. A pair of low, yielding pads separated by a central depression
 // only appears at the rear of the foot. No intersecting heel spheres.
 V collar(double a,double u)const{
  double c=cos(a),s=sin(a),heel=smooth((-c-.275)/.68);
  V q=wall(a,1.);
  V top={-.03+.032*c,.154+.00215*c,.031*s};
  double crest=u*(1.-u),t=u*(.41+.59*u);
  double pad=.0079*heel*(.31+exp(-17*pow(abs(s)-.354,2)));
  double shape=4*crest*(.0022+.0018*s*s+pad);
  V p=mix(q,top,t)+V{shape*c,.017*crest,shape*s};
  p.y+=.0063*heel*crest*(1.-3.2*exp(-31*s*s));
  return p;
 }
 C coat(double a,double v)const{
  double ash=.018*cos(4*a+seed)+.021*cos(7*a+v*.817);
  C hair=tint(fringe,.968+ash+.076*v);
  if((id==1&&index==0)||(id==3&&!front))hair=tint(0xad997d,.965+ash);
  return hero::blendDye(stain(a,1),hair,smooth(v*3.8));
 }
 void draw(Mesh&m)const{
  constexpr int n=88,h=24,band=16;
  int start=m.faces.size();
  m.surface(n,h,horn,4,[&](double u,double v){
   double j=v*h;
   return j<=band?wall(tau*u,j/band):collar(tau*u,(j-band)/(h-band));
  },true,true);
  for(int j=0;j<h;j++)for(int i=0;i<n;i++){
   int k=start+2*(j*n+i);
   double a=tau*(i+.5)/n;
   C c=j<band?stain(a,(j+.5)/band):coat(a,(j+.5-band)/(h-band));
   m.colors[k]=m.colors[k+1]={uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
   if(j>=band)m.kinds[k]=m.kinds[k+1]=23;
  }
  // The frog and sole stay inside the raised edge of the shoe.
  for(int s:{-1,1}){
   m.oval({-.034,.0136,s*.012},{.041,.009,.015},0x41362a,19,13,7);
  }
  m.oval({.008,.014,0},{.064,.008,.051},0x715e49,19,22,6);
  // A slightly dished, U-shaped bent iron. Sweep the section along the
  // outer wall, preserving the gap between the two heels.
  auto shoe=[&](double a,double v,double y){
   V p=wall(a,0);
   V offset{cos(a),0,sin(a)};
   return p+offset*(.0016-.018*v)+Y*(y-.0092);
  };
  constexpr int steps=64;
  constexpr double rim=2.634;
  auto angle=[](double u){return (2*u-1)*rim;};
  struct Pair{double v,y;};
  constexpr Pair section[]={{0,.0024},{0,.0082},{.125,.0101},{.882,.0101},
      {1,.0088},{1,.0015},{.932,0.},{.156,0.}};
  m.surface(8,steps,0x5d574d,5,[&](double u,double v){
   auto q=section[int(lround(8*u))];return shoe(angle(v),q.v,q.y);
  },true,true);
  for(int s:{-1,1}){
   for(int j=0;j<4;j++){
    double a=(.513+.398*j+.041*rand01(j+key+8))*s;
    V p=shoe(a,.48,0.);
    m.rod(p+Y*.0001,p+Y*.0032,.0038,0x332d27,5,5);
    V normal=V{cos(a),0,sin(a)},clench=wall(a,.275+.06*rand01(j+key));
    m.rod(clench-normal*.002,clench+normal*.0019,.0036,0x786855,5,5,.0028);
    m.rod(clench+normal*.0019,clench+normal*.0021-Y*.005,.002,0x564f43,5,5,.0014);
   }
  }
  // Broken, nonuniform hair edge on the coronary band. The root is set
  // into the pastern and the tip hugs the upper wall. No hanging fringe.
  for(int k=0;k<207;k++){
   double w=rand01(key*13+k*47),a=tau*(k+.903*w)/207.;
   double h=.131+.291*rand01(key+k*137+81);
   double depth=.011+(.136+.104*w+.048*sin(7*a+seed))*pow(rand01(key+k+16),1.49);
   V radial{cos(a),0,sin(a)},tangent{sin(a),0,-cos(a)};
   C c=tint(coat(a,.157+.253*w),.901+.317*rand01(k+key+173));
   int base=m.verts.size();
   for(int j=0;j<=4;j++){
    double u=j*.25,v=h*(1-u)-depth*u;
    double phase=a+(.147*(w-.5)-.061*sin(a)+.023*sin(9*a+seed))*u;
    V r=v>=0?collar(phase,v):wall(phase,1.+v);
    r=r+radial*(-.00025+.00281*sin(.87*pi*u)+.0004*u);
    V d=tangent*(.00016+(.00036+.00067*w)*(1.-u));
    m.point(r-d);m.point(r+d);
    if(j){int idx=base+2*j;m.quad(idx-2,idx-1,idx+1,idx,c,23);}
   }
  }
  // Finer grains and streaks of clay adhered to the heel and side wall.
  for(int k=0;k<53;k++){
   double u=rand01(key+k*149),a=rand01(433*k+key+9)*tau;
   double v=.007+u*u*.369;
   V p=wall(a,v),out=V{cos(a),.21,sin(a)}.unit();
   auto l=m.local(vertical(p,out));
   double r=.00091+.00212*rand01(587*k+key);
   C c=tint(0x745139,(.81+.207*rand01(key+k*621))*(1.-.4*damp));
   m.oval({},V{r*1.49,r*.574,r},c,19,6,4);
  }
 }
};
}
