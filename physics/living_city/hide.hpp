#pragma once
#include "mesh.hpp"
// Uniform surface nets in bind space. A single connected hide across the
// croup, thigh, ribs, shoulders, neck, knee, cannon, fetlock and pastern.
// Cells are meshed once, so triangles do not crawl as the animal moves.
namespace hide {
struct Limb{
 V elbow,knee,fetlock,hoof;
 Basis sole{};
};
constexpr V baseNeck{.593,1.364,0};
inline Limb rest(bool front,double side){
 return {{front?.498:-.515,front?.878:.963,.192*side},
         {front?.596:-.769,front?.548:.575,.185*side},
         {front?.595:-.735,.219,.18*side},
         {front?.65:-.68,0,.18*side}};
}
double ell(V p,V c,V r,double angle=0){
 V d=p-c;
 if(angle)d=pitch(-angle).vec(d);
 double x=d.x/r.x,y=d.y/r.y,z=d.z/r.z;
 return (sqrt(x*x+y*y+z*z)-1)*min({r.x,r.y,r.z});
}
double blend(double a,double b,double k){
 double g=max(k-abs(a-b),0.);
 return min(a,b)-.25*g*g/k;
}
double taper(V p,V a,V b,double r1,double r2){
 V d=b-a; double q=sat((p-a).dot(d)/d.dot(d));
 return (p-mix(a,b,q)).length()-(r1+q*(r2-r1));
}
double sculpt(V p){
 p.z=abs(p.z);
 bool fore=p.x>0;
 Limb l=rest(fore,1);
 double d=taper(p,l.fetlock,l.hoof+V{-.018,.102,0},.041,.049);
 d=blend(d,ell(p,l.fetlock,{.055,.061,.052}),.019);
 d=blend(d,taper(p,l.knee,l.fetlock,.041,.032),.016);
 d=blend(d,taper(p,l.knee-X*.031,l.fetlock-X*.019,.021,.021),.011);
 d=blend(d,ell(p,l.knee,{fore?.053:.061,fore?.059:.076,.049}),.018);
 d=blend(d,taper(p,l.knee,l.elbow,fore?.044:.049,fore?.094:.11),.021);
 if(p.y<.47)return d;
 d=blend(d,ell(p,mix(l.elbow,l.knee,.34),{fore?.089:.105,fore?.169:.205,fore?.083:.093},fore?.269:-.529),.021);
 if(p.y<.628)return d;
 // A rising underline towards the flank. Raised croup with a shallow loin.
 double b=ell(p,{.099,1.194,0},{.657,.39,.349},.082);
 b=blend(b,ell(p,{-.491,1.277,0},{.491,.317,.291},-.107),.119);
 b=blend(b,ell(p,{-.704,1.322,.105},{.303,.293,.217},.18),.072);
 b=blend(b,ell(p,{.559,1.235,0},{.356,.423,.28},.02),.139);
 b=blend(b,ell(p,{.405,1.49,0},{.336,.143,.145},.17),.094);
 // Gluteal mass, semitendinosus, quadriceps and stifle.
 b=blend(b,ell(p,{-.713,1.192,.192},{.223,.349,.151},.213),.066);
 b=blend(b,ell(p,{-.796,1.093,.177},{.129,.326,.119},.383),.044);
 b=blend(b,ell(p,{-.575,1.133,.208},{.171,.253,.136},.402),.06);
 b=blend(b,ell(p,{-.538,.982,.202},{.148,.139,.116}),.057);
 // Scapula and pectoral arch.
 b=blend(b,ell(p,{.567,1.274,.2},{.207,.331,.127},.286),.057);
 b=blend(b,ell(p,{.637,1.069,.193},{.144,.226,.117},-.48),.049);
 b=blend(b,ell(p,{.526,1.009,.207},{.127,.211,.106},-.083),.042);
 b=blend(b,ell(p,{.734,1.156,.109},{.137,.211,.109},-.094),.04);
 b=blend(b,ell(p,{.786,1.532,0},{.229,.547,.181},-.594),.084);
 b=blend(b,ell(p,{.895,1.79,0},{.185,.283,.133},-.75),.064);
 b=blend(b,ell(p,{.681,1.675,0},{.109,.346,.119},-.78),.055);
 return blend(d,b,.062);
}
struct Shape{
 vector<V> points;
 vector<Face> faces;
 Shape(){
  constexpr int nx=164,ny=141,nz=61,skip=nx*ny;
  constexpr int delta[3]={1,nx,skip};
  constexpr double cell=.015;
  constexpr V origin{-1.126,-.046,-.45};
  vector<float> sdf(nx*ny*nz);
  vector<int> indices(sdf.size(),-1);
  for(int z=0;z<nz;z++)for(int y=0;y<ny;y++)for(int x=0;x<nx;x++){
   int i=x+y*nx+z*skip;
   V p=origin+V{x*cell,y*cell,z*cell};
   sdf[i]=sculpt(p);
  }
  for(int z=0;z<nz-1;z++)for(int y=0;y<ny-1;y++)for(int x=0;x<nx-1;x++){
   int i=x+y*nx+z*skip;
   V p=origin+V{x*cell,y*cell,z*cell},sum;
   int n=0;
   for(int j=0;j<3;j++){
    V axis[3]={X,Y,Z};
    int h=(j+1)%3,k=(j+2)%3;
    for(int a=0;a<2;a++)for(int b=0;b<2;b++){
     int u=i+a*delta[h]+b*delta[k];
     float s=sdf[u],t=sdf[u+delta[j]];
     if((s<0)==(t<0))continue;
     // Keep contour samples half a millimetre from cell endpoints.
     // Otherwise adjacent dual vertices round onto the same west-street
     // world float and a hind-thigh triangle can invert during flexion.
     sum=sum+(axis[h]*a+axis[k]*b+axis[j]*clamp(double(s/(s-t)),.036,.964));
     n++;
    }
   }
   if(n){
    int v=indices[i]=points.size();points.push_back(p+sum*(cell/n));
    for(int j=0;j<3;j++){
     if((sdf[i]<0)==(sdf[i+delta[j]]<0))continue;
     int h=delta[(j+1)%3],k=delta[(j+2)%3];
     int b=indices[i-h],c=indices[i-h-k],d=indices[i-k];
     if(sdf[i]>=0)swap(b,d);
     if(min({b,c,d})>=0){faces.push_back({v,b,c});faces.push_back({v,c,d});}
    }
   }
  }
 }
};
struct SkinPoint{
 V x;
 int leg;
 double body,neck,heel,calf,upper,tc,tu,rc,ru;
 SkinPoint(V p):x(p),leg((p.x<0?2:0)+(p.z>0)){
  Limb b=rest(leg<2,leg%2?1.:-1.);
  neck=smooth((p.y+.45*p.x-1.513)/.693)*smooth((p.x-.268)/.377);
  double w=(1-neck)*(1-smooth((p.y-b.elbow.y+.05)/.512))*smooth((abs(p.x)-.205)/.25)*smooth((abs(p.z)-.008)/.096);
  body=1-neck-w;
  upper=w*smooth((p.y-b.knee.y+.053)/.106);
  calf=(w-upper)*smooth((p.y-.18)/.096);
  heel=w-calf-upper;
  auto prepare=[&](V a,V z,double &t,double &r){
   t=sat((p.y-z.y)/(a.y-z.y));
   r=(p-mix(z,a,t)).dot(vertical({},a-z).i);
  };
  prepare(b.knee,b.fetlock,tc,rc);prepare(b.elbow,b.knee,tu,ru);
 }
};
struct Rig{
 vector<SkinPoint> weights;
 vector<Face> faces;
 vector<double> tones;
 Rig(){
  Shape shape;
  faces=move(shape.faces);
  weights.reserve(shape.points.size());
  for(V p:shape.points)weights.emplace_back(p);
  tones.reserve(faces.size()*4);
  for(int id=0;id<4;id++)for(Face f:faces){
   V p=shape.points[f.a];
   double dapples=.018*sin(41*p.x+12*sin(4*p.y))*cos(32*p.y+21*p.z)+.014*sin(36*p.z+5*sin(10*p.x));
   double lower=1.-smooth((p.y-.24)/.57);
   tones.push_back(.96+.093*(p.y-1.)+dapples+.027*sin(p.x*9+id)-lower*(id==2?.14:.34));
  }
 }
};
inline const Rig& rig(){static const Rig binding;return binding;}
void draw(Mesh&m,V body,const Basis& neck,const Limb* pose,C fur,int id){
 const Rig& rig=hide::rig();
 struct Change{V hoof,low,mid,top,rc,ru;};
 Change change[4];
 for(int j=0;j<4;j++){
  Limb b=rest(j<2,j%2?1.:-1.),a=pose[j];
  change[j]={a.hoof-b.hoof,a.fetlock-b.fetlock,a.knee-b.knee,a.elbow-b.elbow,
    vertical({},a.knee-a.fetlock).i-vertical({},b.knee-b.fetlock).i,
    vertical({},a.elbow-a.knee).i-vertical({},b.elbow-b.knee).i};
 }
 int offset=m.verts.size();
 for(auto &p:rig.weights){
  auto &k=change[p.leg];
  V d=body*p.body+k.hoof*p.heel;
  if(p.heel>0){
   const Limb& a=pose[p.leg];
   V offset=p.x-(a.hoof-k.hoof);
   // Rotate the pastern with the toe then blend back to the loaded
   // fetlock. A lifted foot should never detach at the coronary band.
   d=d+(a.sole(offset)-offset)*(p.heel*(1.-smooth((p.x.y-.114)/.106)));
   d=d+(k.low-k.hoof)*(p.heel*smooth((p.x.y-.106)/.123));
  }
  if(p.calf>0)d=d+(mix(k.low,k.mid,p.tc)+k.rc*p.rc)*p.calf;
  if(p.upper>0)d=d+(mix(k.mid,k.top,p.tu)+k.ru*p.ru)*p.upper;
  if(p.neck>0)d=d+(neck(p.x-baseNeck)-p.x)*p.neck;
  int index=m.point(p.x+d);
  m.rest(index,4.+p.x.x,p.x.y);
 }
 size_t i=id*rig.faces.size();
 for(Face f:rig.faces)m.tri(offset+f.a,offset+f.b,offset+f.c,tint(fur,rig.tones[i++]),23);
}
}
