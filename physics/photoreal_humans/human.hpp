#pragma once
#include "math49.h"
#include <algorithm>
#include <array>
#include <vector>
#include <stdexcept>
#include <unordered_map>
namespace human49 {
namespace base {
#include "cage.inl"
#include "globe.inl"
}
enum Role {Deckhand,Driver,Gentleman,Woman,Photographer};
enum Part {Head,LeftHand,RightHand};
struct Person {
 Role role=Deckhand;
 Part part=Head;
 int level=2;
 unsigned seed=1848;
 bool groom=true;
 int scalp=90000, beard=14500;
 float blink=0, gazeYaw=0, gazePitch=0; // fraction, then radians
 float curl[5]={0,0,0,0,0}; // additional flexion in radians
 float age()const{return role==Driver?.93f:role==Gentleman?.56f:role==Woman?.24f:.68f;}
};
struct Model {
 std::vector<Vertex> vertex;
 std::vector<Tri> tri;
 std::vector<Material> mat;
 std::vector<V> control;
 std::vector<float> radius;
 std::vector<Segment> segment;
 unsigned strands=0;
 void face(unsigned a,unsigned b,unsigned c,Material m){
  tri.push_back({a,b,c});mat.push_back(m);
 }
 void quad(unsigned a,unsigned b,unsigned c,unsigned d,Material m){
  face(a,b,c,m);face(a,c,d,m);
 }
 template<class Fn> void strand(Fiber type,int steps,float width,Fn path){
  unsigned start=control.size();
  for(int j=-1;j<=steps+1;j++){
   float t=sat(float(j)/steps);
   control.push_back(path(t));
   radius.push_back(width*.5f*(1-.96f*powf(t,2.8f)));
  }
  for(int j=0;j<steps;j++)segment.push_back({start+j,strands,type});
  strands++;
 }
};
namespace detail {
using Index=unsigned;
struct Quad {Index i[4]; Material m;};
struct Mesh {std::vector<V> p; std::vector<Quad> q;};
inline bool nail(int f){
 if(f<3000)f+=6619;
 if(f>=9034&&f<=9039)return true;
 for(int j=0;j<4;j++)
  if(unsigned(f-8360-186*j)<6||unsigned(f-9084-38*j)<2||unsigned(f-9236-38*j)<2)return true;
 return false;
}
inline Mesh extract(Part part,int role=-1){
 Mesh mesh;
 std::array<int,13380> lookup;lookup.fill(-1);
 for(int f=0;f<13378;f++){
  Quad quad{{},nail(f)?Nail:Skin};
  V c{};for(int i:base::faces[f])c+=base::cage[i]*.25f;
  if(part==Head?c.y<510:(part==LeftHand?c.x:-c.x)<360||c.y>325)continue;
  for(int j=0;j<4;j++){
   int k=base::faces[f][j];
   if(lookup[k]<0){lookup[k]=mesh.p.size();V p=base::cage[k];
    if(role>=0){auto d=base::morph[role][k];p+=V{float(d[0]),float(d[1]),float(d[2])}*.01f;}
    mesh.p.push_back(p);}
   quad.i[j]=lookup[k];
  }
  mesh.q.push_back(quad);
 }
 return mesh;
}
// Face and edge points use the unmodified cage. A cropped neck or wrist
// follows the cubic boundary rule even after repeated refinement.
inline Mesh subdivide(const Mesh& m){
 struct Ring {V f{},neighbors{},ends{};int n=0,b=0;};
 struct Edge {Index a,b,id;int n=0;V faces{};};
 Mesh out;out.p=m.p;
 std::vector<Ring> rings(m.p.size());
 std::unordered_map<uint64_t,Edge> edges;
 edges.reserve(m.q.size()*2);
 auto key=[](Index a,Index b){return (uint64_t(std::min(a,b))<<32)|std::max(a,b);};
 for(auto& q:m.q){
  V c{};for(auto a:q.i)c+=m.p[a]*.25f;
  out.p.push_back(c);
  for(int j=0;j<4;j++){
   auto a=q.i[j],b=q.i[(j+1)%4];auto& r=rings[a];r.f+=c;r.n++;
   Edge& e=edges[key(a,b)];e.a=a;e.b=b;e.n++;e.faces+=c;
  }
 }
 for(auto& it:edges){
  auto& e=it.second;auto a=e.a,b=e.b;
  if(e.n>2)throw std::runtime_error("Nonmanifold cage");
  V mid=(m.p[a]+m.p[b])*.5f;
  e.id=out.p.size();out.p.push_back(e.n==1?mid:mid*.5f+e.faces*.25f);
  rings[a].neighbors+=m.p[b];rings[b].neighbors+=m.p[a];
  if(e.n==1){
   rings[a].ends+=m.p[b];rings[b].ends+=m.p[a];rings[a].b++;rings[b].b++;
  }
 }
 for(Index i=0;i<m.p.size();i++){
  auto& r=rings[i];float n=r.n;
  out.p[i]=r.b?m.p[i]*.75f+r.ends*(.25f/r.b):
   (m.p[i]*(n-2)+(r.f+r.neighbors)/n)/n;
 }
 out.q.reserve(4*m.q.size());Index center=m.p.size();
 for(auto& q:m.q){
  for(int j=0;j<4;j++){
   auto a=q.i[j];
   out.q.push_back({{a,edges.at(key(a,q.i[(j+1)%4])).id,center,edges.at(key(a,q.i[(j+3)%4])).id},q.m});
  }
  center++;
 }
 return out;
}
inline V sculpt(V p,const Person& who){
 float x=fabsf(p.x),y=p.y,z=p.z,age=who.age();
 float male=who.role==Woman?0:1, worker=who.role==Deckhand||who.role==Driver;
 float side=p.x<0?-1:1;
 float face=smooth(75,130,z);
 float jaw=bell((y-653)/38)*smooth(25,78,z);
 float nose=bell(x/14)*bell((y-694)/22)*smooth(141,157,z);
 float brow=bell((y-744)/11)*bell((x-26)/28)*face;
 float chin=bell(x/25)*bell((y-631)/16)*face;
 float cheek=bell((x-43)/21)*bell((y-699)/23)*face;
 float lip=bell((y-661)/9)*bell(x/23)*smooth(141,151,z);
 float mouth=bell((x-21)/10)*bell((y-661)/9)*face;
 float neck=smooth(646,594,y);
 float upper=bell((x-31)/14)*bell((y-733)/2.7f)*smooth(128,137,z);
 float lower=bell((x-31)/14)*bell((y-724)/2.7f)*smooth(128,137,z);
 float fold=bell((y-737+.019f*sq(x-31))/.94f)*bell((x-32)/17)*face;
 float bag=bell((y-718-.012f*sq(x-31))/3)*bell((x-32)/15)*face;
 float naso=bell((x-15-.53f*(686-y)+.004f*sq(686-y))/2.7f)*bell((y-671)/16)*face;
 p.y+=(-upper*.84f+lower*.38f)*(.77f+.36f*age+.13f*side);
 p.z+=bag*(.24f+1.08f*age)-fold*(.67f+age)-naso*age*2.5f;
 // Loose lower lid, zygomatic plane and lightly furrowed glabella.
 float trough=bell((y-714-.019f*sq(x-29))/1.4f)*bell((x-29)/14)*face;
 float glabella=bell((x-5-.14f*(y-748))/1.6f)*bell((y-749)/10)*face;
 p.z-=age*(.46f*trough+.91f*glabella);
 p.y+=.44f*side*bell((y-741)/14)*bell((x-27)/23)*face;
 p.z+=bell((y-708)/11)*bell((x-42)/16)*face*.93f;
 p.x*=1+(male*.066f-.03f+worker*.045f)*jaw+.05f*male*cheek+.08f*male*nose+neck*(.19f*male-.06f);
 p.z+=chin*(1+male*1.6f)+nose*(.5f+male*1.3f+age*1.1f)+brow*(male*4+age)-lip*(.4f+male*1.2f)+cheek*(2-4*age)+neck*10;
 p.y+=mouth*(1.12f*side-1.28f*age+.54f)+brow*(.6f*side-.8f*male)-age*cheek*1.8f;
 if(who.role==Gentleman){p.z+=nose*2.4f;p.x*=1-.04f*jaw;}
 if(who.role==Driver){p.y-=nose*2;p.x*=1+.035f*jaw;}
 return p;
}
inline V rotate(V p,V axis,float angle){
 return p*cosf(angle)+cross(axis,p)*sinf(angle)+axis*(dot(axis,p)*(1-cosf(angle)));
}
inline V flex(V p,const Person& who,float& crease){
 float sign=who.part==RightHand?-1:1;p.x*=sign;
 float best=1e8;int digit=0;
 for(int i=0;i<5;i++)for(int j=0;j<3;j++){
  auto a=base::joint[i][j],d=base::joint[i][j+1]-a;
  float dist=len(p-a-d*sat(dot(p-a,d)/dot(d,d)));
  if(dist<best){best=dist;digit=i;}
 }
 auto bone=base::joint[digit];V q=p;
 for(int k=2;k>=0;k--){
  V d=unit(bone[k+1]-bone[k]);
  V axis=unit(cross(d,digit?V{-1,-.48f,-.1f}:V{.6f,-.7f,-.15f}));
  float along=dot(p-bone[k],d);
  crease=fmaxf(crease,bell(along/(k?5.f:8.f))*smooth(21,9,best));
  float weight=smooth(k?-5:-4,k?5:12,along)*smooth(17,10,best);
  q=bone[k]+rotate(q-bone[k],axis,who.curl[digit]*weight*(k==1?1:.62f));
 }
 q.x*=sign;return q;
}
inline void anatomy(Model& model,const Person& who){
 Mesh mesh=extract(who.part),shape=extract(who.part,who.role);
 for(int i=0;i<who.level;i++){mesh=subdivide(mesh);shape=subdivide(shape); }
 for(auto p:mesh.p){
  float crease=0;
  V h=shape.p[model.vertex.size()];
  V posed=who.part==Head?sculpt(h,who):flex(h,who,crease);
  model.vertex.push_back({posed,{},p,crease});
 }
 for(auto& q:mesh.q){
  auto i=q.i;model.quad(i[0],i[1],i[2],i[3],q.m);
  for(int k=0;k<4;k++){
   auto& a=model.vertex[i[k]];
   a.n+=unit(cross(model.vertex[i[(k+1)%4]].p-a.p,model.vertex[i[(k+3)%4]].p-a.p));
  }
 }
 for(auto& a:model.vertex)a.n=unit(a.n);
}
// Lid margin loops in the CC0 topology. The tear and lash roots follow
// the refined cage (the first N vertices retain their original indices).
inline void eyelids(Model& m,float blink){
 if(blink<=0)return;
 for(auto& v:m.vertex){
  V r=v.rest;
  float x=fabsf(r.x)-31.f;
  float w=smooth(17,10,fabsf(x))*smooth(128,136,r.z)*smooth(13,5.3f,fabsf(r.y-728.45f));
  if(w<=0)continue;
  float target=726.62f+.054f*x+.003f*x*x;
  float amount=sat(blink)*w;
  v.p.y+=amount*(target-v.p.y+(r.y>728?.035f:-.035f));
  float radial=sq(x)+sq(v.p.y-728.45f);
  if(radial<36)v.p.z=fmaxf(v.p.z,132.05f+sqrtf(60.84f-radial));
 }
 for(auto& v:m.vertex)v.n={};
 for(auto q:m.tri){
  auto& a=m.vertex[q.a];auto& b=m.vertex[q.b];auto& c=m.vertex[q.c];
  V n=unit(cross(b.p-a.p,c.p-a.p));a.n+=n;b.n+=n;c.n+=n;
 }
 for(auto& v:m.vertex)v.n=unit(v.n);
}
inline void eyes(Model& m,const Person& who){
 Rand rng{who.seed+21};
 Mesh raw=extract(Head);
 for(int side:{-1,1}){
  V center={31.f*side,728.45f,126.5f};
  constexpr int N=112;
  auto look=[&](V p){
   return rotate(rotate(p,V{1,0,0},-who.gazePitch),V{0,1,0},who.gazeYaw-.011f*side);
  };
  // A single welded cornea/sclera boundary. Continue the open posterior
  // profile with a smooth closing arc. No overlapping coplanar layers.
  auto profile=[](float t){
   if(t<=0){float r=5.96f*(1+t);return V{r,0,5.36f+sqrtf(7.8f*7.8f-r*r)};}
   V rings[14]={{5.96f,0,5.36f+sqrtf(7.8f*7.8f-5.96f*5.96f)}};
   for(int i=1;i<=8;i++)rings[i]=base::globeProfile[i-1];
   for(int i=9;i<=13;i++){
    float a=1.972f+(pi-1.972f)*(i-8)/5;
    rings[i]={12*sinf(a),0,12*cosf(a)};
   }
   int k=std::clamp(int(t),0,12);float u=t-k;
   auto at=[&](int j){return rings[std::clamp(j,0,13)];};
   V a=at(k),b=at(k+1);
   V q=mix(a,b,u*u*(3-2*u))+.5f*u*(1-u)*((b-at(k-1))*(1-u)-(at(k+2)-a)*u);
   q.x*=1+.155f*smooth(0,4,t)*smooth(12,8,t);
   return q;
  };
  auto shell=[&](bool iris){
   unsigned start=m.vertex.size();int last=iris?28:110;
   for(int j=0;j<=last;j++){
    float t=iris?float(j)/last:j<32?j/32.f-1:(j-32)/6.f;
    bool pole=j==0||(!iris&&j==last);
    int count=pole?1:N;
    for(int i=0;i<count;i++){
     float a=2*pi*i/N;V d={cosf(a),sinf(a),0};
     auto local=[&](float v){
      auto q=iris?V{6.22f*v,0,9.28f+.024f*sq(6.22f*v)}:profile(v);
      return d*q.x+V{0,0,q.z};
     };
     V p=local(t);
     V n=pole?V{0,0,j==0?1.f:-1.f}:unit(cross(local(t+.001f)-local(t-.001f),V{-d.y,d.x,0}));
     m.vertex.push_back({center+look(p),look(n),p,0});
    }
    if(j==0)continue;
    Material mat=iris?Iris:j<=32?Cornea:Globe;
    unsigned prev=start+1+(j-2)*N,cur=prev+N;
    for(int i=0;i<N;i++){
     unsigned h=(i+1)%N;
     if(j==1)m.face(start,cur+i,cur+h,mat);
     else if(pole)m.face(prev+i,cur,prev+h,mat);
     else m.quad(prev+i,cur+i,cur+h,prev+h,mat);
    }
   }
  };
  shell(false);shell(true);
  for(int upper=0;upper<2;upper++){
   std::vector<V> path;
   for(int k:upper?std::vector<int>{6847,6844,6841,6838,6785,6784,6790,6793,6796,6799,6802,6805}:
                  std::vector<int>{6853,6856,6837,6834,6831,6828,6825,6820,6817,6814,6811,6808,6805}){
    V p=base::cage[k];p.x*=side;
    auto it=std::min_element(raw.p.begin(),raw.p.end(),[&](V a,V b){return len(a-p)<len(b-p);});
    path.push_back(m.vertex[it-raw.p.begin()].p);
   }
   auto eval=[&](float u){
    float f=sat(u)*(path.size()-1);int i=std::min(int(f),int(path.size())-2);f-=i;
    auto sample=[&](int j){return path[std::clamp(j,0,int(path.size())-1)];};
    V a=sample(i),b=sample(i+1);
    return mix(a,b,f*f*(3-2*f))+.5f*f*(1-f)*((b-sample(i-1))*(1-f)-(sample(i+2)-a)*f);
   };
   if(!upper){
    unsigned start=m.vertex.size();
    for(int j=0;j<=84;j++)for(int i=0;i<12;i++){
     float a=2*pi*i/12;
     V n={0,cosf(a),sinf(a)};
     V p=eval(j/84.f)+V{0,.08f,-.2f}+n*.175f;
     m.vertex.push_back({p,n,p-center,0});
     if(j){unsigned k=start+(j-1)*12+i,h=start+(j-1)*12+(i+1)%12;
      m.quad(k,h,h+12,k+12,Tear);}
    }
   }
   if(!who.groom)continue;
   int count=upper?60:30;
   for(int i=0;i<count;i++){
    float u=.07f+.86f*(i+rng())/count;
    V p=eval(u)+V{0,(upper?1:-1)*rng()*.32f,-.17f};
    float length=(upper?7.8f:4.1f)*(.72f+.34f*rng())*(.6f+.4f*sinf(pi*u));
    float dx=side*(.94f*u-.18f+.14f*rng.sym());
    m.strand(Lash,5,.055f+.019f*rng(),[&](float t){
     return p+length*t*V{dx,upper?-.19f+.78f*t:-.14f-.52f*t,1-.39f*t};
    });
   }
  }
 }
}
struct Emitter {
 std::vector<double> cdf;
 std::vector<unsigned> id;
 double total=0;
 void add(unsigned i,double w){if(w>0){total+=w;cdf.push_back(total);id.push_back(i);}}
 Vertex sample(const Model& m,Rand& rng)const{
  if(id.empty())throw std::runtime_error("No eligible follicles");
  auto q=m.tri[id[std::lower_bound(cdf.begin(),cdf.end(),rng()*total)-cdf.begin()]];
  auto& a=m.vertex[q.a];auto& b=m.vertex[q.b];auto& c=m.vertex[q.c];
  float u=sqrtf(rng()),v=rng();
  return {mix(a.p,mix(b.p,c.p,v),u),unit(mix(a.n,mix(b.n,c.n,v),u)),mix(a.rest,mix(b.rest,c.rest,v),u),0};
 }
};
inline void groom(Model& m,const Person& who){
 Rand rng{who.seed};
 Emitter scalp,beard,brow;
 for(unsigned i=0;i<m.tri.size();i++){
  Tri q=m.tri[i];
  auto a=m.vertex[q.a],b=m.vertex[q.b],c=m.vertex[q.c];
  V p=(a.rest+b.rest+c.rest)/3;
  float x=fabsf(p.x),y=p.y,z=p.z;
  float w=len(cross(b.p-a.p,c.p-a.p));
  float front=800-17*bell((x-48)/15)-6*bell(x/12)+who.age()*6;
  float edge=661+83*smooth(-10,38,z)+12*smooth(60,95,z)+(front-753)*smooth(91,135,z);
  edge+=2.6f*sinf(.31f*x+.21f*z)+1.9f*sinf(.57f*z+.4f*p.x);
  float earZone=smooth(22,35,z)*smooth(80,70,z)*smooth(758,740,y);
  float temple=smooth(57,68,x)*smooth(67,79,z)*smooth(101,83,z)*smooth(704,731,y);
  float hair=fmaxf(who.role==Woman?0.f:temple,smooth(edge-5,edge+6,y));
  if(who.role==Woman)hair*=smooth(728,754,y)+smooth(44,11,z)*(1-smooth(728,754,y));
  if(y>644&&x<79)scalp.add(i,w*hair*(1-earZone));
  if(z>113&&a.n.z>.31f&&x>9&&x<57){
   float u=(x-10)/47;
   float line=744+5*sinf(u*pi)-4*u*u+.72f*sinf(p.x*.41f);
   brow.add(i,w*bell((y-line)/(3.12f-1.85f*u))*smooth(9,17,x)*smooth(57,49,x));
  }
  float burn=smooth(55,66,x)*smooth(63,75,z)*smooth(108,82,z)*smooth(653+.12f*z,676+.24f*z,y)*smooth(744,728,y);
  float jaw=smooth(668+.59f*x,651+.55f*x,y)*smooth(609,625,y)*smooth(69,112,z);
  float moustache=smooth(682,674,y)*smooth(666,671,y+.3f*x)*smooth(30,20,x)*smooth(136,151,z);
  float clear=smooth(1,1.34f,sq(x/23)+sq((y-660)/10));
  beard.add(i,w*(burn*3.45f+clear*(jaw+2.75f*moustache))*smooth(0,.55f,a.n.z+fabsf(a.n.x)));
 }
 for(int i=0;i<who.scalp;i++){
  auto root=scalp.sample(m,rng);
  V n=root.n,p=root.p,r=root.rest;
  float side=r.x>0?1:-1;
  float crown=smooth(740,825,r.y);
  float part=who.role==Woman?tanhf(r.x*.6f):tanhf((r.x+29+.09f*(r.z-110))*.4f);
  float lockX=floorf(p.x/6+.5f)*6,lockY=floorf(p.y/6+.5f)*6,lockZ=floorf(p.z/6+.5f)*6;
  V clump=V{lockX,lockY,lockZ}-p;
  clump=clump-n*dot(n,clump);
  float flow=.16f*sinf(.15f*p.x+.09f*p.z)+.1f*sinf(.23f*p.y);
  V guide={part*(.65f+flow)*crown,-1.1f*(1-crown)+.62f*smooth(104,145,r.z),-1.2f+flow};
  if(r.z<18)guide={side*.1f,-1,-.4f};
  if(who.role==Woman){
   // Centre part with gathered locks coiled only from occipital roots.
   guide={part*crown*.96f,(741-r.y)/81,-1.57f};
   if(r.z<-12&&r.y>705&&r.y<786){
    float phase=atan2f(p.y-741,p.x),radius=11+18*rng();
    float drift=rng.sym()*5,turn=5.3f+2.7f*rng();
    m.strand(Scalp,19,.055f+.03f*rng(),[&](float t){
     float u=smooth(.06f,.39f,t),theta=phase+turn*fmaxf(0,t-.2f);
     float rad=radius*(1-.29f*t)+drift*sinf(theta*.9f);
     V coil={cosf(theta)*rad,741+sinf(theta)*rad,-45-33*sqrtf(sat(1-sq(rad/34)))*sinf(pi*t)+drift*.65f};
     return mix(p-n*.18f+n*(25*t),coil,u);
    });
    continue;
   }
  }
  float nearEar=smooth(763,729,r.y)*smooth(49,68,fabsf(r.x));
  float temple=smooth(64,78,r.z);
  guide=mix(guide,V{0,-1,.14f},nearEar*temple);
  guide=mix(guide,V{0,-.26f,-1},nearEar*(1-temple)*smooth(9,37,r.z));
  V tangent=unit(guide-n*dot(guide,n)),binormal=unit(cross(n,tangent));
  float length=(26+49*crown+12*smooth(90,133,r.z))*(.77f+.43f*rng());
  length*=1-.42f*nearEar*temple;
  float lift=(4+12*crown)*(1+flow+.16f*rng.sym());
  float wave=1.12f+2.05f*rng(),phase=.16f*p.x+.18f*p.z+.27f*rng.sym();
  float spread=1.65f*rng.sym(),fly=rng()<.022f?9*rng():0;
  if(who.role==Gentleman){lift*=.86f;wave*=.67f;}
  if(who.role==Driver){length*=.83f;wave*=1.28f;}
  if(who.role==Woman){length*=1.08f;lift*=.82f;if(r.z>64&&r.y<759)length*=.52f;}
  m.strand(Scalp,9,.055f+.03f*rng(),[&](float t){
   float a=t*length/94;
   float h=(lift+fly)*sinf(2.38f*t)+wave*t*sinf(8*t+phase);
   V q=p+n*(94*(cosf(a)-1)+h-.18f)+tangent*(94*sinf(a))+
    binormal*(t*spread+wave*t*cosf(6*t+phase))+clump*(.64f*sinf(2.5f*t))+V{0,-7*t*t,0};
   float guard=smooth(26,43,q.z)*smooth(76,61,q.z)*smooth(747,730,q.y)*smooth(54,69,fabsf(q.x));
   q.x-=side*guard*smooth(0,.25f,t)*fmaxf(0,fabsf(q.x)-64);
   return q;
  });
 }
 for(int i=0;i<(who.role==Woman?0:who.beard);i++){
  auto root=beard.sample(m,rng);V n=root.n,p=root.p,r=root.rest;
  float x=fabsf(r.x),side=r.x>0?1:-1;
  float burn=smooth(48,64,x)*smooth(665,707,r.y)*smooth(112,79,r.z);
  float lip=smooth(661,673,r.y)*smooth(27,15,x);
  float length=(2.05f+burn*14+lip*8+(who.role==Driver?5:0))*(.52f+.79f*rng());
  if(who.role==Gentleman)length*=.26f+.74f*burn;
  V d=V{side*(1.25f*lip+.39f*rng.sym()),-1,.18f*rng.sym()};
  d=unit(d-n*dot(n,d));V b=cross(d,n);
  float phase=rng()*6.28f;
  m.strand(Beard,4,.058f+.027f*rng(),[&](float t){
   return p-n*.085f+length*t*(d*.85f+n*(.54f-.31f*t)+b*(.116f*sinf(5*t+phase)));
  });
 }
 for(int i=0;i<800;i++){
  auto root=brow.sample(m,rng);V n=root.n,p=root.p,r=root.rest;
  V d={(r.x>0?1.f:-1.f),.75f-.026f*(fabsf(r.x)-12)+.25f*rng.sym(),0};
  d=unit(d-n*dot(d,n));
  float length=5.5f+6*rng();
  m.strand(Brow,4,.055f+.025f*rng(),[&](float t){
   return p+d*length*t+n*(length*t*(.49f-.37f*t)-.045f);
  });
 }
}
}
inline Model build(const Person& who){
 if(who.level<0||who.level>3||unsigned(who.role)>4||unsigned(who.part)>2)throw std::invalid_argument("Invalid human preset");
 Model m;detail::anatomy(m,who);
 if(who.part==Head){if(who.groom)detail::groom(m,who);detail::eyelids(m,who.blink);detail::eyes(m,who);}
 return m;
}
struct CurveAttributes {
 int32_t start;
 uint8_t kind;
 std::array<uint8_t,3> color;
};
inline CurveAttributes curveAttributes(const Segment& s,const Person& who){
 uint8_t k=s.kind==Scalp?42:s.kind==Beard?44:43;
 Rand rng{who.seed+hash49(s.id)};
 float tone=.77f+.49f*rng();
 bool grey=rng()<.014f+.11f*who.age();
 V base=grey?V{137,126,108}:s.kind==Lash?V{39,29,24}:s.kind==Brow?V{54,36,27}:
       who.role==Driver?V{85,63,45}:V{68,43,27};
 V c=base*tone;
 return {int32_t(s.start),k,{uint8_t(c.x),uint8_t(c.y),uint8_t(c.z)}};
}
inline void personLocal(Model& model,Part part,int side){
 V origin={0,697.5f,16.07f},x={0,0,1},y={0,1,0},z={-1,0,0};
 if(part!=Head){
  float s=part==LeftHand?1:-1;
  origin={s*431.18f,245.18f,175.66f};
  y=unit(V{s*460.83f,188.62f,247.9f}-origin);
  z=unit(cross(V{-s*24.99f,26.66f,52.03f},y));
  x=cross(y,z);
  if(side*s<0)z=-z;
 }
 auto rotateLocal=[&](V v){return V{dot(v,x),dot(v,y),dot(v,z)};};
 for(auto& v:model.vertex){v.p=rotateLocal(v.p-origin)*.001f;v.n=rotateLocal(v.n);}
 for(auto& v:model.control)v=rotateLocal(v-origin)*.001f;
 for(auto& r:model.radius)r*=.001f;
 if(dot(cross(x,y),z)<0)for(auto& q:model.tri)std::swap(q.b,q.c);
}
}
