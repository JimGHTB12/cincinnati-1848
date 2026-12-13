#pragma once
#include "dq.hpp"
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <map>
#ifdef BAKE50
#include "xpbd.hpp"
#endif
namespace fifty {
struct Context {
 int id=-1,side=0;double time=0;
};
inline thread_local Context current;
struct Costume {
 Context previous;
 Costume(int id,double t):previous(current){current={id,0,t};}
 ~Costume(){current=previous;}
};
struct Quant{int16_t x,y,z;V unpack()const{return V{double(x),double(y),double(z)}*(1./120000.);}};
struct Record {
 int key,n,h,first,last;
};
struct Clip {
 Record rec;vector<Quant> data;
};
#ifdef BAKE50
inline map<int,unique_ptr<PanelSolve>> panels;
inline map<int,Clip> clips;
inline Collider collider;inline int tick,first,last;
inline double windScale=1;
#else
inline const map<int,Clip>& clips50(){
 static const map<int,Clip> result=[](){
  const char* dir=getenv("CINE50_DIR");
  if(!dir)throw runtime_error("CINE50_DIR unset");
  ifstream file(string(dir)+"/cloth.bin",ios::binary);map<int,Clip> clips;
  int magic=0,count=0;file.read((char*)&magic,4);file.read((char*)&count,4);
  if(!file||magic!=5002||count<1||count>512)throw runtime_error("cloth header");
  while(count--){
   Record h;
   if(!file.read((char*)&h,sizeof(h))||h.n<3||h.n>128||h.h<3||h.h>96||h.first<0||h.last>1440||h.first>=h.last||clips.count(h.key))throw runtime_error("cloth record");
   Clip& c=clips[h.key];c.rec=h;c.data.resize((h.n+1)*(h.h+1)*(h.last-h.first+1));
   if(!file.read((char*)c.data.data(),sizeof(Quant)*c.data.size()))throw runtime_error("cloth data");
  }
  return clips;
 }();
 return result;
}
#endif
struct Draped {
 int n,h; bool loop;vector<V> dx;double amount=0;
 template<class Pattern>Draped(Mesh&m,int kind,int N,int H,bool closed,bool flax,Pattern pattern):n(N),h(H),loop(closed){
  int key=current.id*10+kind;
#ifdef BAKE50
  vector<V> p;
  for(int j=0;j<=h;j++)for(int i=0;i<=n;i++)p.push_back(m.root(pattern(closed&&i==n?0.:i/double(n),j/double(h))));
  auto& state=panels[key];
  if(!state){
   state=make_unique<PanelSolve>(n,h,kind,closed,flax,p);
   for(int i=0;i<32;i++)state->step(p,collider,1.,current.time,windScale);
  }
  for(double f:{.5,1.})state->step(p,collider,f,current.time,windScale);
  if(tick%2||tick<first*2)return;
  Clip& c=clips[key];c.rec={key,n,h,first,last};
  if(c.data.size()!=p.size()*(tick/2-first))throw runtime_error("panel clock");
  auto pack=[](double x){
   if(!isfinite(x)||abs(x)>.269)throw runtime_error("unstable cloth");
   return int16_t(lround(x*120000));
  };
  for(size_t i=0;i<p.size();i++){
   V delta=localPoint(m.root,state->x[i])-localPoint(m.root,p[i]);
   c.data.push_back({pack(delta.x),pack(delta.y),pack(delta.z)});
  }
#else
  const auto& clips=clips50();auto it=clips.find(key);if(it==clips.end())return;
  const Clip& c=it->second;const auto& r=c.rec;
  double frame=current.time*24.;
  if(frame<=r.first||frame>=r.last)return;
  if(r.n!=n||r.h!=h)throw runtime_error("garment topology");
  int a=int(frame)-r.first,k=(n+1)*(h+1);double f=frame-floor(frame);
  double blend=amount=smooth((frame-r.first)/6.)*smooth((r.last-frame)/6.);
  dx.reserve(k);
  for(int i=0;i<k;i++){
   auto get=[&](int j){return c.data[k*clamp(a+j,0,r.last-r.first)+i].unpack();};
   dx.push_back(cubic(get(-1),get(0),get(1),get(2),f)*blend);
  }
#endif
 }
 static V cubic(V p,V q,V r,V s,double f){
  return q+(r-p+((p*2-q*5+r*4-s)+(q*3-r*3+s-p)*f)*f)*(.5*f);
 }
 V operator()(double u,double v)const{
  if(dx.empty())return {};
  double a=(loop?fract(u):sat(u))*n,b=sat(v)*h;
  int i=min(n-1,int(a)),j=min(h-1,int(b));a-=i;b-=j;
  auto row=[&](int y){
   auto p=[&](int x){return dx[clamp(y,0,h)*(n+1)+(loop?(x+n)%n:clamp(x,0,n))];};
   return cubic(p(i-1),p(i),p(i+1),p(i+2),a);
  };
  return cubic(row(j-1),row(j),row(j+1),row(j+2),b);
 }
};
}
