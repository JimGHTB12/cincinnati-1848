#pragma once
// Included after living_city/hide.hpp and traces.hpp. All small-scale features
// live in bind space. Never use frame number / projected size to seed a groom.
namespace hero {
inline C blendDye(C a,C b,double f){
 auto ch=[&](int s){return C(((a>>s)&255)*(1-sat(f))+((b>>s)&255)*sat(f)+.5)<<s;};
 return ch(0)|ch(8)|ch(16);
}
inline C coat(int id){return array<C,4>{0x633924,0x432b21,0xafa18b,0x80472a}[id];}
inline double field(V p,int seed){
 int x=int(floor(p.x)),y=int(floor(p.y)),z=int(floor(p.z));
 V f{smooth(p.x-x),smooth(p.y-y),smooth(p.z-z)};
 double n=0;
 for(int i:{0,1})for(int j:{0,1})for(int k:{0,1})
  n+=(i?f.x:1-f.x)*(j?f.y:1-f.y)*(k?f.z:1-f.z)*rand01((x+i)*431+(y+j)*7331+(z+k)*71+seed);
 return n;
}
struct Pelt{
 vector<V> normal;
 vector<double> relief;
 vector<array<C,4>> colors;
 explicit Pelt(const hide::Rig& r){
  normal.resize(r.weights.size());
  for(Face f:r.faces){
   V p=r.weights[f.a].x;
   V n=(r.weights[f.b].x-p).cross(r.weights[f.c].x-p);
   for(int j:{f.a,f.b,f.c})normal[j]=normal[j]+n;
  }
  for(size_t i=0;i<normal.size();i++){
   normal[i]=normal[i].unit();V p=r.weights[i].x;
   double x=p.x,y=p.y,z=abs(p.z);
   // Oblique triceps, scapular spine, brachiocephalicus, hip and stifle.
   double h=.013*bump((x-.56+.29*(y-1.26))/.092,(y-1.26)/.24)
           -.009*bump((x-.418+.31*(y-1.25))/.034,(y-1.23)/.197)
           +.012*bump((x-.693-.52*(y-1.45))/.067,(y-1.495)/.251)
           -.009*bump((x-.763-.54*(y-1.45))/.032,(y-1.55)/.187)
           +.011*bump((x+.775+.39*(y-1.2))/.088,(y-1.23)/.218)
           -.008*bump((x+.678+.36*(y-1.16))/.039,(y-1.13)/.19)
           -.013*bump((x+.393)/.108,(y-1.34)/.109)
           +.009*bump((x+.517)/.078,(y-1.44)/.091)
           +.0027*bump((x-.03)/.29,(y-1.22)/.219)*cos(63*(x-.33*y+.41*(y-1.2)*(y-1.2)));
   h*=smooth((z-.071)/.139);
   h-=.009*gaussian(z/.032)*bump((x+.766)/.19,(y-1.56)/.13);
   h+=.0017*(field(p*38,301)-.5);
   relief.push_back(h);
  }
  for(Face f:r.faces){
   V p=(r.weights[f.a].x+r.weights[f.b].x+r.weights[f.c].x)*(1./3);
   array<C,4> c;
   for(int id=0;id<4;id++){
    double dirt=field(p*31,67+id),speck=field(p*114,311+id);
    double d=field(p*11+X*(.36*sin(13*p.y)),23+id);
    double ring=gaussian((d-.38)/.097);
    double dark=1-smooth((p.y-.29)/.563);
    double value=.956+.096*(p.y-1.)+.135*(field(p*3,51+id)-.5)
                 +(.054+(id==2?.106:0))*(ring-.4)+.084*(speck-.5)-dark*(id==2?.136:.366);
    C dye=tint(coat(id),value);
    if((id==3&&p.x<0)||(id==1&&p.z<0&&p.x>0))
     dye=blendDye(dye,0xb8a38a,smooth((.337+.065*dirt+.033*speck-p.y)/.046));
    double silt=smooth((.57-p.y)/.434)*(.16+.74*smooth((dirt+.56*speck-.862)*6));
    c[id]=blendDye(dye,0x806248,silt);
   }
   colors.push_back(c);
  }
 }
};
inline bool horse(Mesh&m,V body,const Basis& neck,const hide::Limb* pose,C,int id,double t,double theta,double speed){
 static const hide::Rig r;
 static const Pelt skin(r);
 // Use module's canonical deformation exactly, then sculpt in the local frame.
 size_t start=m.verts.size(),face=m.faces.size();
 hide::draw(m,body,neck,pose,coat(id),id);
 double breath=.0054*sin(2.38*t+id+.33*sin(.87*t));
 for(size_t i=0;i<r.weights.size();i++){
  V p=r.weights[i].x;double side=p.z<0?-1:1;
  double stretch=sin(theta+.54)*side*speed;
  double lift=breath*bump((p.x+.143)/.362,(p.y-1.153)/.29)
     +.006*stretch*bump((p.x-.58)/.194,(p.y-1.197)/.188)
     -.005*stretch*bump((p.x+.617)/.172,(p.y-1.101)/.193);
  m.verts[start+i]=V(m.verts[start+i])+m.root.vec(skin.normal[i])*(skin.relief[i]+lift);
 }
 for(size_t j=0;j<r.faces.size();j++){
  C dye=skin.colors[j][id];
  m.colors[face+j]={uint8_t(dye>>16),uint8_t(dye>>8),uint8_t(dye)};
  m.kinds[face+j]=23;
 }
 // Comb tapered grazing fibres along the neck and flank, fanning about
 // a flank whorl. Narrow facets give a directional lobe in the tracer.
 for(size_t j=0;j<r.faces.size();j+=3){
  Face f=r.faces[j];V p=r.weights[f.a].x;
  V a=m.verts[start+f.a],b=m.verts[start+f.b],c=m.verts[start+f.c];
  V n=(b-a).cross(c-a).unit();
  double u=rand01(j+37),v=(1-u)*rand01(j+313);
  V base=a+(b-a)*u+(c-a)*v;
  double w=bump((p.x+.368)/.226,(p.y-1.238)/.209);
  V comb=m.root.vec({-smooth((p.y-.48)/.55)+w*8*(p.y-1.236),
       -.36-.83*(1-smooth((p.y-.46)/.51))-w*8*(p.x+.36),.31*sin(p.z*6)});
  V across=n.cross(comb).unit(),along=across.cross(n);
  V tip=base+along*(.006+.007*u)+n*(.0013+.0017*v);
  V edge=across*(.00063+.00072*v);
  int k=m.verts.size();
  m.verts.emplace_back(base-edge-n*.00026);m.verts.emplace_back(base+edge-n*.00026);m.verts.emplace_back(tip);
  m.tri(k,k+2,k+1,tint(skin.colors[j][id],.91+.38*rand01(j+94)),23);
 }
 return true;
}
}
