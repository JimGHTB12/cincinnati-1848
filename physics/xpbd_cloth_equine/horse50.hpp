#pragma once
#include "dq.hpp"
#include <fstream>
#include <stdexcept>
#include <string>
namespace fifty {
inline string asset(const char* name){
 const char* dir=getenv("CINE50_DIR");
 if(!dir)throw runtime_error("set CINE50_DIR to the actor50 data directory");
 return string(dir)+"/"+name;
}
struct Influence {
 V p; float neck,limb,mid,low,hoof,breath;int leg;
 explicit Influence(V v):p(v){
  bool front=p.x>0; leg=(front?0:2)+(p.z>0);
  neck=smooth((p.y+.45*p.x-1.505)/.69)*smooth((p.x-.266)/.39);
  limb=smooth((1.25-p.y)/.498)*smooth((abs(p.x)-.141)/.235)*smooth((abs(p.z)-.025)/.083);
  mid=smooth(((front?.965:1.075)-p.y)/.233);
  low=smooth(((front?.625:.657)-p.y)/.162);
  hoof=smooth((.26-p.y)/.12);
  breath=bump((p.x+.12)/.401,(p.y-1.13)/.26)*smooth(abs(p.z)/.295);
 }
};
struct Palette{
 DQ body,neck,leg[4][4];double inhale,bearing;
 Palette(V b,const Basis& n,const hide::Limb* pose,int id,double t){
  body=DQ::rigid({},b); Q q=Q::frame(n);
  neck=DQ::rigid(q,n.o-q.rot(hide::baseNeck));
  bearing=carter::Motion(id==2,t).bear;
  inhale=.006*sin(2.38*t+id+.33*sin(.87*t));
  for(int i=0;i<4;i++){
   hide::Limb r=hide::rest(i<2,i%2?1:-1),s=pose[i];
   leg[i][0]=DQ::rigid({},s.elbow-r.elbow);
   leg[i][1]=DQ::bone(r.elbow,r.knee,s.elbow,s.knee);
   leg[i][2]=DQ::bone(r.knee,r.fetlock,s.knee,s.fetlock);
   Q sole=Q::frame(s.sole);
   leg[i][3]=DQ::rigid(sole,s.hoof+s.sole.o-sole.rot(r.hoof));
  }
 }
 V operator()(const Influence& w)const{
  V p=w.p;p.z+=(p.z>0?1:-1)*inhale*w.breath;
  DQ x=body.blend(neck,w.neck);
  if(w.limb>0){
   const DQ*l=leg[w.leg];
   DQ y=l[0].blend(l[1],w.mid).blend(l[2],w.low).blend(l[3],w.hoof);
   x=x.blend(y,w.limb);
  }
  // The near shoulder spans the blend between elbow, neck and ribs.
  // Carry the same displacement into the collar and mane guides.
  V q=x(p);
  if(bearing>0){
   double slide=smooth((p.x-.034)/.478)*smooth((p.z+.245)/.456)
           *smooth((p.y-.786)/.406)*(1.-w.neck)*(1.-w.limb);
   q=q+V{-.021,-.051,.013}*(slide*bearing);
  }
  return q;
 }
};
struct Template {
 vector<Influence> skin;
 vector<Face> faces;
 vector<array<C,4>> dyes;
 array<V,96> crest{};
 explicit Template(const char* file){
  ifstream in(asset(file),ios::binary);int h[3];
  if(!in.read((char*)h,sizeof(h))||h[0]!=501||h[1]<30000||h[1]>200000||h[2]<60000||h[2]>400000)throw runtime_error("invalid equine asset");
  vector<Point> v(h[1],V{});faces.resize(h[2]);
  if(!in.read((char*)v.data(),v.size()*sizeof(Point))||!in.read((char*)faces.data(),faces.size()*sizeof(Face)))throw runtime_error("truncated equine");
  vector<V> normal(v.size());
  for(auto [a,b,c]:faces){
   V n=(V(v.at(b))-v.at(a)).cross(V(v.at(c))-v.at(a));
   for(int i:{a,b,c})normal[i]=normal[i]+n;
  }
  array<double,96> best;best.fill(-1e9);
  skin.reserve(v.size());
  for(int i=0;i<h[1];i++){
   V p=v[i]; double x=p.x,y=p.y,z=abs(p.z);
   double side=smooth((z-.087)/.116),r=x-.519+.36*(y-1.25);
   double relief=side*(.008*bump(r/.096,(y-1.28)/.23)-.005*bump((r+.109)/.041,(y-1.25)/.18)
      +.007*bump((x+.72+.32*(y-1.24))/.15,(y-1.3)/.21)
      +.0021*cos(62*(x-.342*y+.33*(y-1.2)*(y-1.2)))*bump((x-.01)/.31,(y-1.18)/.21));
   double tendon=x-(x>0?.55:-.785);
   relief+=.0035*bump(tendon/.019,(y-.37)/.129);
   p=p+normal[i].unit()*relief;
   skin.emplace_back(p);
   int u=round((p.x-.42)*95/.55);
   if(u>=0&&u<96&&p.y-.21*abs(p.z)>best[u]){best[u]=p.y-.21*abs(p.z);crest[u]=p;}
  }
  for(int j=0;j<96;j++)if(best[j]<0){
   int k=0;for(int i=1;i<96;i++)if(best[i]>0&&(best[k]<0||abs(i-j)<abs(k-j)))k=i;
   crest[j]=crest[k];
  }
  for(int n=0;n<4;n++){auto c=crest;for(int j=1;j<95;j++)crest[j]=(c[j-1]+c[j]*2+c[j+1])*.25;}
  dyes.resize(faces.size());
  for(size_t j=0;j<faces.size();j++){
   auto [a,b,c]=faces[j];V p=(skin[a].p+skin[b].p+skin[c].p)*(1./3);
   double d=hero::field(p*12,70),dust=hero::field(p*29,49),pigment=hero::field(p*3,89);
   double leg=1-smooth((p.y-.28)/.64);
   for(int id=0;id<4;id++){
    double value=.967+.145*(pigment-.5)+.075*(dust-.5)+.078*(p.y-1.1)
      +(.031+(id==2?.036:0))*(gaussian((d-.41)/.153)-.28)-leg*(id==2?.155:.29);
    C dye=tint(hero::coat(id),value);
    if((id==1&&p.x>0&&p.z<0)||(id==3&&p.x<0))
     dye=hero::blendDye(dye,0xb7ab98,smooth((.353+.063*dust-p.y)/.044));
    dye=hero::blendDye(dye,0x735d49,.49*leg*smooth((dust-.41)*4));
    dyes[j][id]=dye;
   }
  }
 }
};
inline const Template& rig50(){static const Template r("horse.bin");return r;}
inline void hide50(Mesh&m,V body,const Basis& neck,const hide::Limb* pose,int id,double t){
 const auto&r=rig50();Palette x(body,neck,pose,id,t);
 int base=m.verts.size();m.verts.reserve(base+r.skin.size());
 for(const auto&w:r.skin){
  int i=m.point(x(w));if(m.binding())m.rest(i,(id==2?28.:4.)+w.p.x,w.p.y);
 }
 for(size_t j=0;j<r.faces.size();j++){
  auto [a,b,c]=r.faces[j]; C col=r.dyes[j][id];
  if(id==2){
   double wet=smooth((.565-r.skin[a].p.y)/.346)*smooth((t-2.6)*.46);
   col=tint(col,1-.32*wet);
  }
  m.tri(base+a,base+b,base+c,col,23);
 }
}
struct Stream {
 vector<Point> points;vector<float> radii; vector<int> starts; vector<RGB> colors;
 template<class F> void strand(Basis root,int n,double radius,C color,F path){
  int start=points.size();
  for(int k=-1;k<=n+1;k++){
   double u=clamp(k/double(n),0.,1.);
   points.emplace_back(root(path(u)));
   radii.push_back(radius*(1-.89*pow(u,1.55))*root.i.length());
   if(k>=0&&k<n){
    starts.push_back(start+k);colors.push_back({uint8_t(color>>16),uint8_t(color>>8),uint8_t(color)});
   }
  }
 }
};
inline void hair50(Basis root,V body,const Basis& neck,const hide::Limb* pose,int id,double t,double a,double speed,Stream& out){
 const auto&r=rig50();Palette x(body,neck,pose,id,t);
 C dye=id==2?0x54483b:id==1?0x231c18:0x2e211a;
 for(int i=0;i<41;i++){
  brush::Lock lock(id,i,body,t,a,speed,pose);
  for(int j=0;j<43;j++){
   int key=lock.key+j*737;double w=rand01(key+19),phi=tau*rand01(key+51);
   double spread=.022*sqrt(w),len=.74+.26*rand01(key+32);
   out.strand(root,12,.00038+.00056*rand01(key+1),tint(dye,.68+.67*rand01(key+3)),[&](double u){
    double angle=phi+1.2*u+.57*sin(9*u+phi);
    double width=spread*(.47+.57*u)+.006*u*sin(13*u+phi);
    return lock.at(u*len)+V{cos(angle)*width,0,sin(angle)*width};
   });
  }
 }
 for(int i=0;i<96;i++)for(int j=0;j<21;j++){
  int k=i*53+j+id*1729;double f=i/95.,w=rand01(k+1),phi=tau*rand01(k+37);
  int s=(id%2?-1:1)*(rand01(k+54)<.26?-1:1);
  V b=r.crest[i]+V{.008*(w-.5),-.008,.008*sin(phi)};
  double len=(.156+.126*rand01(k+74))*(1-.31*f);
  out.strand(root,7,.00032+.00051*rand01(k+51),tint(dye,.61+.83*rand01(k+777)),[&](double u){
   double fly=.017*sin(pi*u),wind=.012*sin(4*t+8*f-3.8*u)+.012*speed*sin(a-2.8*u);
   V p=b+V{-.06*u*u+.009*u*sin(phi+6*u),fly-len*u*u,
       s*((.17-.056*f+.024*w)*sin(1.54*u)+fly+.009*u*sin(9*u+phi))};
   return x(Influence(p))+V{wind*u,.5*wind*u*u,s*wind*u*u};
  });
 }
}
}
namespace fifty {inline thread_local Stream* collect=nullptr;}
