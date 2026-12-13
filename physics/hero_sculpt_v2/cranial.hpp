#pragma once
// Include after the declaration of life28::Head. Unit is the metre.
// The neck and both pinnae are displacements of the same closed skull.
// The existing ocular surfaces, vermilion and hairline sample h.at().
namespace sculpt31 {
inline double ridge(double x){return exp(-x*x);}
inline double spot(double a,double b){return exp(-a*a-b*b);}
inline double angular(double a){return atan2(sin(a),cos(a));}
inline double auricle(double x,double y,double s){
 // Roll the helix around the concha. A forked antihelix, intertragal notch,
 // scapha, tragus and lobule create soft shadow rather than concentric tubes.
 double u=(x+.014+.19*(y+.013))/.0155;
 double v=(y+.016+.0011*s)/.0302;
 double r=hypot(u*(1.-.18*v),v);
 double rim=.0068*ridge((r-.875)/.134)*(1.-.56*spot((u-.72)/.39,(v+.29)/.24));
 double bowl=.0115*ridge(r/.93)-.0064*spot((u-.082)/.398,(v+.043)/.44);
 double fork=.0047*spot((u+.354-.52*v*v)/.13,(v-.084)/.478)
           +.0031*spot((v-.353-.24*u)/.107,(u-.035)/.45);
 return rim+bowl+fork+.0057*spot((u-.464)/.19,(v+.174)/.183)
      +.0054*spot((u-.196)/.39,(v+.79)/.29)-.003*spot((u-.18)/.19,(v+.277)/.091);
}
}
#include "features.hpp"
namespace sculpt31 {
template<class Head>
inline V throat(const Head& h,V p,double a,double y,double nod,double yawAngle){
 double c=cos(a),s=sin(a);
 if(y>=-.067)return p;
 double v=sat((y+.185)/.126);
 double band=.0041*ridge((abs(a)-.38-1.03*v)/.142)*ridge((v-.53)/.47);
 double throat=.0043*spot(a/.33,(v-.493)/.125);
 double larynx=.0021*spot(a/.17,(v-.517)/.069);
 double hollow=-.0043*spot((abs(a)-.91)/.37,(v-.21)/.31);
 double ten=band+throat+larynx+hollow+.0014*sin(a*3+v+h.q);
 V neck{-.019+.003*v+(.061+.009*pow(1-v,3)+ten)*c,y,(.055+.011*pow(1-v,3)+ten)*s};
 double w=1-smooth((v-.06)/.81);
 V axis{-.023,0,0};
 neck=axis+pitch(-nod*w)(yaw(-yawAngle*.24*w)(neck-axis));
 double flare=ridge((y+.086)/.012);
 p.z*=1+.046*flare;
 p.x+=.0011*flare-.001*ridge((y+.067)/.006);
 p.y=y;
 // The anterior mandibular edge rolls under the chin more quickly than
 // the posterior ramus returns to the sternomastoid.
 double blend=smooth((y+.112-.008*max(0.,-c))/(.041-.024*max(0.,c)));
 return mix(neck,p,blend);
}
template<class H>
inline V follicle(const H& h,double z,double y,double nod,double yawAngle){
 int s=z>0?1:-1;double l=0,r=1.47;
 for(int j=0;j<12;j++){
  double a=(l+r)*.5;
  V p=throat(h,h.relief(h.f.contour(s*a,y)),s*a,y,nod,yawAngle);
  if(abs(p.z)>abs(z))r=a;else l=a;
 }
 double a=(l+r)*.5*s;
 return expression(h,throat(h,h.relief(h.f.contour(a,y)),a,y,nod,yawAngle));
}
template<class Head>
inline void cranium(Mesh&m,const Head& h,C skin,bool cap,double nod=0.,double yawAngle=0.,const EyeLine* aims=nullptr){
 constexpr int n=448,rows=256;
 int first=m.verts.size();
 vector<V> vertices;vertices.reserve((rows+1)*n);
 vector<V> dye;dye.reserve((rows+1)*n);
 auto channel=[](double v){return unsigned(clamp(lround(v),0l,255l));};
 V base{double(skin>>16),double(skin>>8&255),double(skin&255)};
 // Distribute angular samples around the face, both ears and the occiput.
 // Interpolate a monotone table. Mirror only topology, not facial relief.
 for(int j=0;j<=rows;j++){
  for(int i=0;i<n;i++){
   int k=min(i,n-i);
   double a=k<=41?.215*k/41:k<=131?.215+.487*(k-41)/90:
            k<=158?.702+.68*(k-131)/27:k<=201?1.382+.589*(k-158)/43:
            1.971+(pi-1.971)*(k-201)/23;
   double sign=i<=n/2?1.:-1.;a*=sign;
   double c=cos(a),s=sin(a),side=abs(s);
   Eyelid eye(h,.075*s);
   EyeLine aim=aims?aims[sign>=0]:EyeLine{};
   double y=j<=25?-.185+.076*j/25:j<=45?-.109+.036*(j-25)/20:
            j<=86?-.073+.026*(j-45)/41:j<=123?-.047+.019*(j-86)/37:
            j<=134?-.028+.010*(j-123)/11:j<=208?eye.height(j-134):
            j<=228?.018+.024*(j-208)/20:.042+.081*(j-228)/28;
   double jaw=smooth((y+.111)/.027);
   V p=h.relief(h.f.contour(a,max(-.101,y)));
   p=throat(h,p,a,y,nod,yawAngle);
   p=cornea(h,eye,expression(h,p),aim);
   if(cap&&p.y>.041){
    double shrink=smooth((p.y-.041)/.071);
    p.y-=.021*shrink;p.x*=1-.14*shrink;p.z*=1-.17*shrink;
   }
   double ear=side>.85?auricle(p.x,y,sign):0;
   p.z+=sign*ear;
   double z=abs(p.z),face=smooth((p.x-.029)/.044);
   double hollow=spot((z-.032)/.021,(y+.002)/.011);
   double flush=spot((z-.041)/.022,(y+.026)/.022)+.51*spot(z/.018,(y+.032)/.013);
   double tone=1-face*(.208*hollow+.12*spot(z/.017,(y+.04)/.008))
      -.102*ridge((y+.104)/.017)*max(c,0.)+.031*sin(a*7+84*y+h.q)*sin(12*a-61*y);
   double stubble=h.female?0.:.219*smooth((-.046-y+.013*side)/.034)*jaw;
   V col=mix(base*tone,V{60,53,51},stubble);
   col=col+V{9,-5,-4}*(face*flush+ear*60);
   bool wet=false;
   col=opticTone(h,eye,aim,p,complexion(h,p,col),wet);
   vertices.push_back(p);dye.push_back(col);
   int id=m.point(p);m.rest(id,(wet?14.:12.)+p.z,y);
  }
 }
 auto tri=[&](int a,int b,int c){
  V rgb=(dye[a]+dye[b]+dye[c])*(1./3);
  m.tri(first+a,first+b,first+c,channel(rgb.x)<<16|channel(rgb.y)<<8|channel(rgb.z),14);
 };
 for(int j=0;j<rows;j++)for(int i=0;i<n;i++){
  int a=j*n+i,b=j*n+(i+1)%n;
  tri(a,a+n,b+n);tri(a,b+n,b);
 }
 for(int end:{0,1}){
  int v=end*rows*n;
  V center{};
  for(int i=0;i<n;i++)center=center+vertices[v+i]*(1./n);
  int hub=m.point(center+Y*(end?.0014:-.0014))-first;
  m.rest(first+hub,12.,center.y);
  dye.push_back(base);
  for(int i=0;i<n;i++){
   int a=v+i,b=v+(i+1)%n;
   if(end)swap(a,b);
   tri(hub,a,b);
  }
 }
}
}
