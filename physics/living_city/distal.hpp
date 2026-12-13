#pragma once
#include "hide.hpp"
namespace distal {
// Sample pigmentation once in the bind shape. Face RGB in the world stream
// is constant inside each triangle. Confine it to the low spatial frequencies
// of the coat. Clotted clay and long strands get their own attached surfaces.
struct Groom{
 struct Patch{int index;array<C,4> pigment;double blend;};
 struct Anchor {
  Face f;
  double u,v,size,r;
  int key;
 };
 vector<Patch> dye;
 vector<Anchor> grains,locks;
 int faces;
 explicit Groom(const hide::Rig&r):faces(int(r.faces.size())){
  for(int j=0;j<faces;j++){
   Face f=r.faces[j];
   V a=r.weights[f.a].x,b=r.weights[f.b].x,c=r.weights[f.c].x;
   V p=(a+b+c)*(1./3.);
   if(p.y>=.865)continue;
   Patch q{j,{},smooth((.865-p.y)/.19)};
   const int leg=r.weights[f.a].leg;
   V ref=hide::rest(leg<2,leg%2?1:-1).hoof;
   for(int id=0;id<4;id++){
    double sock=0;
    if((id==3&&p.x<0)||(id==1&&p.x>0&&p.z<0)){
     sock=smooth((.418+.038*(hero::field(p*7,id*15+81)-.5)-p.y)/.107);
    }
    double base=.917+.107*(p.y-.72)+.073*(hero::field(p*3,51+id)-.5);
    double shade=(id==2?.139:.298)*(1-smooth((p.y-.238)/.544));
    C col=tint(hero::coat(id),base-shade);
    col=hero::blendDye(col,0xb5a286,sock);
    double dust=(.048+.192*hero::field(p*4,id*17+43))*smooth((.519-p.y)/.395);
    q.pigment[id]=hero::blendDye(col,id==2?0x766755:0x795435,dust);
   }
   dye.push_back(q);
   if(p.y<.094||p.y>.594)continue;
   double area=(b-a).cross(c-a).length();
   double mud=(.063+.74*pow(1.-smooth((p.y-.143)/.447),3.3))*area/.000207;
   double plume=gaussian((p.y-.201)/.042)*smooth((ref.x-.054-p.x)/.034);
   auto bind=[&](int key,double size){
    double u=rand01(key+19),v=(1.-u)*rand01(key+93);
    return Anchor{f,u,v,size,rand01(key*7+53),key};
   };
   if(rand01(j+379)<mud)grains.push_back(bind(j,.00047+.00266*pow(rand01(j+58),3)));
   // Thickest in the hollow of the pastern. The clusters taper into
   // the short guard hairs of the cannon rather than a level black cuff.
   for(int k=0;k<3;k++){
    int key=j*3+k;
    if(rand01(key+13)<.95*plume)
     locks.push_back(bind(key,.0071+.068*pow(plume,.524)*(.2+.8*rand01(key+11))));
   }
  }
 }
};
inline void finish(Mesh&m,int first,int base,int id,double time,double theta,double speed){
 static const Groom part(hide::rig());
 for(auto &q:part.dye){
  RGB& orig=m.colors[first+q.index];
  C tint0=(C(orig.r)<<16)|(C(orig.g)<<8)|C(orig.b);
  C dye=hero::blendDye(tint0,q.pigment[id],q.blend);
  orig=life28::packed(dye);
  if(!(q.index%4))m.colors[first+part.faces+q.index/4]=life28::packed(tint(dye,.962+.104*rand01(q.index+94)));
 }
 // Bind points are barycentric coordinates on the *deformed* leg. Even
 // the smallest specks stick during flexion and as the leg enters shade.
 struct Sample{V p,n,side,down;};
 auto eval=[&](const Groom::Anchor&q){
  auto vertex=[&](int i){return porter::toLocal(m.root,m.verts[base+i]);};
  V a=vertex(q.f.a),b=vertex(q.f.b)-a,c=vertex(q.f.c)-a;
  V n=b.cross(c).unit(),p=a+b*q.u+c*q.v;
  V d=V{-.137,-1.,.036};
  V side=n.cross(d).unit();
  return Sample{p,n,side,side.cross(n)};
 };
 for(auto&q:part.grains){
  Sample a=eval(q);
  double s=q.size,wet=smooth((.234-a.p.y)/.183);
  V p=a.p+a.n*(.097*s);
  V u=a.side*s,v=(a.down+a.side*(.715*(q.r-.5)))*s*(.716+1.604*rand01(q.key+445));
  int i=m.point(p+a.n*s*(.259+.618*q.r));
  C c=tint(0x775638,.648+.414*rand01(q.key+771)-.171*wet);
  for(int j=0;j<6;j++){
   double phi=tau*j/6.;
   double detail=.686+.511*rand01(7*q.key+j);
   m.point(p+(u*cos(phi)+v*sin(phi))*detail-a.n*(s*.151));
  }
  for(int j=0;j<6;j++)m.tri(i,i+1+(j+1)%6,i+1+j,tint(c,.93+.122*rand01(q.key*6+j+211)),19);
 }
 for(auto&q:part.locks){
  Sample s=eval(q);
  V root=s.p-s.n*.00034;
  double gleam=.866+.351*rand01(q.key+38);
  bool light=(id==3&&s.p.x<0)||(id==1&&s.p.z<0&&s.p.x>0);
  C c=tint(light?0xb2997a:id==2?0x867765:id==0?0x402b20:0x34271e,gleam);
  double delay=tau*q.r+.31*id;
  V side=s.n.cross(Y).unit();
  int k=m.verts.size();
  for(int j=0;j<=5;j++){
   double u=j/5.;
   double wave=.00092*sin(5*u+delay)+.0019*sin(2.1*time+delay-2*u)+.0032*speed*cos(2*theta-.8-2*u);
   V core=root+(Y*(-u)+X*(-.221*u*u)+s.n*(.148*sin(2.34*u)+.11*u))*q.size;
   core=core+(side*(wave+(.009*q.r-.0045)*u)+X*wave)*u;
   V w=side*(.00014+(.00047+.00051*q.r)*(1.-u));
   m.point(core-w);m.point(core+w);
   if(j)m.quad(k+2*j-2,k+2*j-1,k+2*j+1,k+2*j,c,23);
  }
 }
}
}
