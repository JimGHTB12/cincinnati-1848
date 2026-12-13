#pragma once
// Include after Person, the actions and portrait.hpp. No rendering state or
// texture lookup. Only human49::personLocal converts the head to metres.
#include "../photoreal_humans/refinement.hpp"
#include <mutex>
namespace rig28 {
inline bool selected(int id){
 switch(id){
  case 3:case 4:case 5:case 16:case 19:case 20:case 21:case 28:case 29:
  case 31:case 32:case 37:case 41:return true;
  default:return false;
 }
}
inline Basis basis(const V*r){return {r[0],r[1],r[2],r[3]};}
inline V inverseVector(const Basis& f,V d){
 return {d.dot(f.i)/f.i.dot(f.i),d.dot(f.j)/f.j.dot(f.j),d.dot(f.k)/f.k.dot(f.k)};
}
inline V local(const Basis& f,V p){return inverseVector(f,p-f.o);}
inline V vector49(human49::V x){return {x.x,x.y,x.z};}
inline C pack(V c){
 auto byte=[](double x){return C(clamp(int(x+.5),0,255));};
 return (byte(c.x)<<16)|(byte(c.y)<<8)|byte(c.z);
}
inline V rgb(C c){return {double(c>>16&255),double(c>>8&255),double(c&255)};}
inline double sqr(double z){return z*z;}
inline double spot(double x,double y){return exp(-x*x-y*y);}
inline double ramp(double x,double a,double b){return smooth((x-a)/(b-a));}
inline constexpr V pupil{.08084,0,0};
inline constexpr V offset{-.02959,-.03095,0};
struct Character {
 Person p;
 double t;
 Basis eye,chest;
 life28::Head h;
 human49::Person preset;
 Character(Person person,double time,Basis head,Basis chestFrame,bool groom):
   p(person),t(time),eye(head),chest(chestFrame),h(p,t,p.dress==SHAWL){
  int id=p.id;
  preset.role=p.dress==SHAWL?human49::Woman:
       p.dress==COACHMAN||id==16||id==19||id==41?human49::Driver:
       p.dress==LINEN?human49::Deckhand:human49::Gentleman;
  preset.seed=1848u+unsigned(id)*12109u;
  preset.part=human49::Head;
  preset.level=id==28||id==37?2:1;
  preset.groom=groom;
  preset.scalp=id==28||id==37?19600:9600;
  preset.beard=id==28||id==37?4800:2100;
  preset.blink=float(clamp(1.-h.open,0.,.975));
  double yaw=.012*sin(2.18*t+h.q),up=.006*sin(2.47*t+.77*h.q);
  auto follow=[&](V goal,double w){
   V d=local(eye,goal)-pupil;
   // Source +X is actor left. personLocal rotates it to scene -Z.
   yaw+=w*(clamp(-atan2(d.z,d.x),-.397,.397)-yaw);
   up+=w*(clamp(atan2(d.y,hypot(d.x,d.z)),-.307,.26)-up);
  };
  if(id==28){
   follow(life28::yawlTarget(t),gestures::cue(t,18.33,19.67,.474,.271));
   double fall=gestures::cue(t,19.391,20.67,.29,.404);
   up-=.138*fall;
   yaw-=.043*fall;
  }
  if(id==4||id==5){
   exchange08::Sheet page(t);
   follow(page.point(id==4?.45:.67,id==4?.42:.63),gestures::cue(t,33.7,37.44,.61,.72));
  }
  if(id==20||id==21)follow(life28::pollTarget(t),life28::notice(p,t+.089));
  preset.gazeYaw=float(yaw);preset.gazePitch=float(up);
 }
 // The neck is pinned to the actual collar, not rotated with the chin.
 // The upper face and every hair guide share the same metric transform.
 V fit(V v)const{
  V a=v+offset;
  double x=a.x,y=a.y,z=a.z;
  double mask=ramp(x,.037,.094);
  double jaw=ramp(y,-.040,-.083)*mask;
  double cheek=spot((abs(z)-.027)/.012,(y+.064)/.010)*mask;
  a.y+=h.smile*cheek-h.part*(.84*jaw+.29*mask*spot(z/.026,(y+.072)/.009));
  a.x-=.38*h.part*jaw;
  // Preserve the eye line while allowing different alar widths and jaw
  // angles. Seeded identities remain constant over both shutter endpoints.
  double individuality=cos(h.q*.81);
  a.z*=1.+individuality*.039*spot(z/.067,(y+.066)/.05);
  a.x+=.0024*sin(h.q)*mask*spot(z/.013,(y+.033)/.022);
  double cover=ramp(y,.013,.056);
  double cap=p.dress==LINEN&&p.id%3==1;
  a.y-=cover*(cap?.016:.009)*ramp(y,.036,.120);
  double brim=ramp(y,.011,.058);
  a.x-=brim*(.007+.010*ramp(x,.05,.094));
  a.z*=1.-.042*brim;
  if(y<-.076){
   double skin=ramp(y,-.076,-.134)*(1.-ramp(x,.032,.072));
   double w=ramp(y,-.079,-.134);
   V lower{.004+.968*(x+.021),.526+(y+.134)*1.32,z*.958};
   lower.x=.082*tanh(lower.x/.082);
   // Keep a continuous falloff along the sternomastoid into the yoke.
   a=mix(a,local(eye,chest(lower)),skin*w);
  }
  return a;
 }
};
inline C pigment(const Character& who,human49::Material mat,V r){
 if(mat==human49::Globe)return 0xc6b59e;
 if(mat==human49::Tear)return 0x9a6151;
 if(mat==human49::Cornea||mat==human49::Iris){
  // The production cornea is opaque, so the visible iris and pupil also
  // belong on the anterior profile. Radius follows the rotated eye.
  double radius=hypot(r.x,r.y);
  double fibre=sin(43*atan2(r.y,r.x)+.74*radius);
  V iris=(who.p.id%3==1?V{70,73,61}:V{88,60,39})*(.84+.21*fibre);
  iris=iris*(1.-.48*ramp(radius,4.59,5.78));
  return pack(mix(V{14,11,10},iris,ramp(radius,1.79,2.28)));
 }
 V c=rgb(who.p.skin);
 // Dark roots where the cropped hair grows. Keep the ears and the
 // bare neck out of the hairline, using the groom's rest-space mask.
 if(who.p.id==37||who.p.id==32){
  double edge=661+83*ramp(r.z,-10,38)+12*ramp(r.z,60,95);
  edge+=2.6*sin(.31*abs(r.x)+.21*r.z)+1.9*sin(.57*r.z+.4*r.x);
  double crop=ramp(r.y,edge-5,edge+11)*ramp(r.z,72.,34.)*ramp(abs(r.x),79.,69.);
  c=mix(c,who.p.id==37?V{32,25,21}:V{47,34,27},.94*crop);
 }
 double x=r.x,y=r.y-728.45;
 double front=ramp(r.z,70.,129.);
 double mouth=front*spot(x/26.,(y+67.)/5.7);
 double warm=front*(.62*spot((abs(x)-42.)/22.,(y+23.)/25.)+.28*spot(x/12.,(y+34.)/17.));
 double root=front*spot((abs(x)-32.)/24.,(y+1.)/11.3);
 double brow=front*spot((abs(x)-31.)/23.,(y-12.4)/3.65);
 double beard=who.p.dress==SHAWL?0.:front*ramp(-y,46.,84.)*(.52+.24*cos(who.h.q));
 c=V{c.x*(1.+.087*warm),c.y*(1.-.079*warm),c.z*(1.-.046*warm)};
 c=mix(c,V{c.x*.956,c.y*.614,c.z*.745},mouth);
 return pack(c*(1.-.184*root-.24*brow-.169*beard));
}
struct Stream {
 vector<Point> points;
 vector<float> radii;
 vector<int> starts;
 vector<RGB> colors;
 vector<uint8_t> kinds;
};
// Templates contain the unposed subdivided CC0 cage. Eyelids, eyes,
// lashes, beard and neck are posed in actor space on the current sample.
struct Template {
 human49::Model cage;
 std::once_flag cageReady,locksReady;
 human49::Model locks;
 vector<human49::CurveAttributes> attributes;
};
inline Template& source(const Character& who){
 static Template data[42];
 auto& cache=data[who.p.id];
 std::call_once(cache.cageReady,[&]{human49::detail::anatomy(cache.cage,who.preset);});
 if(who.preset.groom)std::call_once(cache.locksReady,[&]{
  auto model=cache.cage;
  human49::detail::groom(model,who.preset);
  // This stream is cached across random seeks. Dynamic lashes use pose().
  auto neutral=who.preset;
  neutral.blink=0;
  human49::refine::reviseCurves(model,neutral);
  human49::personLocal(model,human49::Head,1);
  cache.locks.control.swap(model.control);
  cache.locks.radius.swap(model.radius);
  cache.attributes.reserve(model.segment.size());
  for(auto& seg:model.segment)cache.attributes.push_back(human49::curveAttributes(seg,who.preset));
 });
 return cache;
}
inline human49::Model pose(const Character& who,const Template& cache){
 human49::Model v;
 // The actor recomputes smooth normals in double precision after fitting.
 // No need for a second face-normal pass inside the lid deformation.
 v.vertex.reserve(cache.cage.vertex.size()+32600);
 v.vertex.assign(cache.cage.vertex.begin(),cache.cage.vertex.end());
 human49::detail::eyelids(v,who.preset.blink);
 // A hard projection to the globe would merge the front and back of
 // each eyelid. Retain at least 24 percent of the original thickness, and
 // ease into contact so the open eye has no step at the start of a blink.
 if(who.preset.blink>0){
  float u=.76f*human49::smooth(0,.61f,who.preset.blink);
  for(size_t i=0;i<v.vertex.size();++i){
   float z=cache.cage.vertex[i].p.z;
   v.vertex[i].p.z=z+u*(v.vertex[i].p.z-z);
  }
 }
 human49::detail::eyes(v,who.preset);
 human49::refine::pose(v,cache.cage.vertex.size(),who.preset);
 human49::personLocal(v,human49::Head,1);
 // The tear strip follows a 3D arc. A fixed YZ section at either
 // canthus can be tangent to the arc and disappear after quantization.
 // Parallel transport the section and give it a stable lateral tangent.
 constexpr int stride=1+109*112+1+1+28*112+85*12;
 if(v.vertex.size()!=cache.cage.vertex.size()+2*stride)
  throw std::runtime_error("Unexpected human49 lacrimal topology");
 for(int side=0;side<2;side++){
  int base=int(cache.cage.vertex.size())+(side+1)*stride-85*12;
  auto centre=[&](int j){
   int i=base+12*clamp(j,0,84);
   return (vector49(v.vertex[i].p)+vector49(v.vertex[i+6].p))*.5;
  };
  V prev=centre(0),axis=Y;
  for(int j=0;j<=84;j+=2){
   V c=centre(j),tangent=(centre(j+2)-prev).unit();
   V b=tangent.cross(axis).unit();axis=b.cross(tangent);
   for(int i=0;i<12;i+=2){
    double a=2*pi*i/12;
    V q=c+(axis*cos(a)+b*sin(a))*.000175;
    v.vertex[base+12*j+i].p={float(q.x),float(q.y),float(q.z)};
   }
   prev=c;
  }
 }
 return v;
}
// The production vertex buffer is float32 in world metres. At the far bank
// one ULP is 61 micrometres. A 112-sector fan with a 186 micrometre first
// ring would merge adjacent vertices, especially during a blink. Retain the
// owner's actual profile, reduce sectors near both poles and zipper rings
// without a seam. This is independent of distance and shutter phase.
template<class Output>inline void ocular(unsigned start,unsigned count,Output face){
 constexpr unsigned N=112, stride=1+109*N+1+1+28*N+85*12;
 if(count!=start+2*stride)throw std::runtime_error("Unexpected human49 eye topology");
 for(int side=0;side<2;side++){
  for(int iris=0;iris<2;iris++){
   int last=iris?28:110;
   unsigned prev=start;
   int n=1;
   for(int j=2;j<=last;j+=2){
    bool pole=!iris&&j==last;
    int band=iris?j:std::min(j,last-j);
    int m=pole?1:band<=2?14:band<=6?28:56;
    unsigned cur=start+1+(j-1)*N;
    auto a=[&](int i){return prev+(i%n)*(N/n);};
    auto b=[&](int i){return cur+(i%m)*(N/m);};
    auto mat=iris?human49::Iris:j<=32?human49::Cornea:human49::Globe;
    if(n==1)for(int k=0;k<m;k++)face(prev,b(k),b(k+1),mat);
    else if(m==1)for(int k=0;k<n;k++)face(a(k),cur,a(k+1),mat);
    else for(int i=0,k=0;i<n||k<m;){
     if((k+1)*n<=(i+1)*m){face(a(i),b(k),b(k+1),mat);++k;}
     else{face(a(i),b(k),a(i+1),mat);++i;}
    }
    n=m;prev=cur;
   }
   start+=iris?1+28*N:1+109*N+1;
  }
  for(unsigned j=0;j<84;j+=2)for(unsigned i=0;i<12;i+=2){
   unsigned k=start+j*12+i,h=start+j*12+(i+2)%12;
   face(k,h,h+24,human49::Tear);face(k,h+24,k+24,human49::Tear);
  }
  start+=85*12;
 }
}
// Optional bind-pass hooks. Emit CC0 local XYZ in millimetres and actual
// face material, including both sides of a shared cornea/globe boundary.
using RecordVertex=void(*)(int,int,V);
using RecordFace=void(*)(int,int,human49::Material);
inline thread_local RecordVertex bindVertex=nullptr;
inline thread_local RecordFace bindFace=nullptr;
inline void head(Mesh&m,const Person&p,double t){
 if(!selected(p.id))return;
 auto& a=life28::atlas;
 bool match=a.id==p.id&&(a.chest({.023,.699,0})-m.root.o).length()<.001;
 Basis chest=match?a.chest:m.root*Basis{{-.023,-.699,0}};
 a.id=-1;
 Character who(p,t,m.root,chest,false);
 auto& cache=source(who);
 auto& body=cache.cage;
 auto model=pose(who,cache);
 vector<int> remap(model.vertex.size(),-1);
 auto point=[&](unsigned i,human49::Material mat){
  if(remap[i]>=0)return remap[i];
  auto& v=model.vertex[i];V r=vector49(v.rest);
  int k=m.point(who.fit(vector49(v.p)));remap[i]=k;
  if(m.binding()){
   if(bindVertex)bindVertex(k,p.id,r);
   if(mat==human49::Skin)m.rest(k,12.-r.x*.001,(r.y-728.45)*.001);
   else m.rest(k,(mat==human49::Iris?14.04:mat==human49::Tear?14.075:14.)-r.x*.001,r.y*.001);
  }
  return k;
 };
 auto triangle=[&](unsigned i,unsigned j,unsigned k,human49::Material mat){
  V r=(vector49(model.vertex[i].rest)+vector49(model.vertex[j].rest)+vector49(model.vertex[k].rest))*(1./3.);
  if(mat==human49::Skin&&r.y<594.)return;
  int a=point(i,mat),b=point(j,mat),c=point(k,mat);
  if(m.binding()&&bindFace)bindFace(int(m.faces.size()),p.id,mat);
  m.tri(a,b,c,pigment(who,mat,r),14);
 };
 for(size_t i=0;i<body.tri.size();i++){
  auto f=body.tri[i];triangle(f.a,f.b,f.c,body.mat[i]);
 }
 ocular(unsigned(body.vertex.size()),unsigned(model.vertex.size()),triangle);
}
template<class Output>
inline void hair(Basis headFrame,Basis chestFrame,int id,int outfit,double t,Output& out){
 if(!selected(id))return;
 Person p{id,Dress(outfit),0,0,headFrame.i.length()};
 Character who(p,t,headFrame,chestFrame,true);
 auto& cache=source(who);
 auto model=pose(who,cache);
 double scale=round(headFrame.i.length()*1.e9)*1.e-9;
 auto append=[&](const human49::Model& m,const vector<human49::CurveAttributes>* attrs){
  int base=int(out.points.size());
  for(size_t i=0;i<m.control.size();i++){
   out.points.emplace_back(headFrame(who.fit(vector49(m.control[i]))));
   out.radii.push_back(float(m.radius[i]*scale));
  }
  auto push=[&](human49::CurveAttributes q){
   out.starts.push_back(base+q.start);out.kinds.push_back(q.kind);
   if(q.kind==42&&(id==37||id==32)){
    // Short dark hair under felt, without the random silver-strand dye.
    double tone=.78+.38*rand01(q.start+id);
    C c=tint(id==37?0x231d19:0x34261f,tone);
    out.colors.push_back({uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)});
   }else out.colors.push_back({q.color[0],q.color[1],q.color[2]});
  };
  if(attrs)for(auto q:*attrs)push(q);
  else for(auto& s:m.segment)push(human49::curveAttributes(s,who.preset));
 };
 append(cache.locks,&cache.attributes);append(model,nullptr);
}
}
