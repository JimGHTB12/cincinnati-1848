#pragma once
#include <algorithm>
#include <array>
#include <vector>
#include <cmath>
#include <cstdint>
#include <cstring>
using namespace std;
using C=unsigned;
constexpr double pi=M_PI, tau=2*pi;
constexpr C wood=0x88603d,iron=0x3c3632,brass=0xab804b,leather=0x37251c,black=0x252221,hemp=0x978262;
struct V{
 double x=0,y=0,z=0;
 V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
 V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
 V operator*(double s)const{return {x*s,y*s,z*s};}
 double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
 V cross(V b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
 double length()const{return sqrt(dot(*this));}
 V unit()const{return *this*(1/max(length(),1e-12));}
};
constexpr V X{1,0,0},Y{0,1,0},Z{0,0,1};
V mix(V a,V b,double f){return a+(b-a)*f;}
double sat(double x){return clamp(x,0.,1.);}
double smooth(double x){x=sat(x);return x*x*(3-2*x);}
double fract(double x){return x-floor(x);}
double rand01(int n){uint32_t x=n*0x9e3779b9u;x^=x>>16;x*=0x85ebca6bu;x^=x>>13;return x/4294967296.;}
C tint(C c,double f){
 auto v=[&](int i){return min(255u,C(((c>>i)&255)*f+.5))<<i;};return v(16)|v(8)|v(0);
}
struct Basis{
 V o={},i=X,j=Y,k=Z;
 V vec(V v)const{return i*v.x+j*v.y+k*v.z;}
 V operator()(V v)const{return o+vec(v);}
 Basis operator*(Basis b)const{return {(*this)(b.o),vec(b.i),vec(b.j),vec(b.k)};}
};
Basis yaw(double a,V o={},double s=1){
 return {o,{s*cos(a),0,s*sin(a)},Y*s,{-s*sin(a),0,s*cos(a)}};
}
Basis pitch(double a,V o={}){return {o,{cos(a),sin(a),0},{-sin(a),cos(a),0},Z};}
Basis vertical(V p,V y,V ref=Z){
 y=y.unit();V x=y.cross(abs(y.dot(ref))>.97?X:ref).unit();return {p,x,y,x.cross(y)};
}
struct Point{float x,y,z;Point(V v):x(v.x),y(v.y),z(v.z){} operator V()const{return {x,y,z};}};
struct Face{int a,b,c;};
struct RGB{uint8_t r,g,b;};
struct Ring{double y,rx,rz,x=0,z=0;};
// Enabled only while sampling a bind pose, once per requested group.
inline thread_local bool restPass=false;
struct Mesh{
 vector<Point> verts,normals;
 vector<Face> faces;
 vector<RGB> colors;
 vector<uint8_t> kinds;
 Basis root;
 struct Chart{int first,width,rows;double originU,originV;};
 vector<Chart> charts;
 // Separate vertices carry the two metric coordinates of a periodic
 // seam. Their shared normal preserves the uninterrupted curvature.
 vector<pair<int,int>> tangentSeams;
 struct SoftPatch {int vertex,count,face,triangles;};
 vector<SoftPatch> polished;
 void softPatch(int vertex,int count,int face,int triangles){
  polished.push_back({vertex,count,face,triangles});
 }
 struct Coordinate{int index;float u,v;};
 vector<Coordinate> specified;
 bool binding()const{return restPass;}
 void rest(int index,double u,double v){
  if(restPass)specified.push_back({index,float(u),float(v)});
 }
 // Map named local axes on actors' bare skin, preserving organ scale
 // regardless of the actor's height, roll or bearing.
 void imprint(int first,double region,V u,V v){
  if(!binding())return;
  V a=root.vec(u),b=root.vec(v);
  for(int i=first;i<int(verts.size());i++){
   V p=V(verts[i])-root.o;
   rest(i,region+p.dot(a)/a.dot(a),p.dot(b)/b.dot(b));
  }
 }
 // Each leather piece owns a separate, seam-cut strip. The vertex labels
 // are stable even as the cart, arms and tack move in different directions.
 void chart(int first,int width,int rows,double originU=0,double originV=0){
  if(binding())charts.push_back({first,width,rows,originU,originV});
 }
 void seam(int first,int width,int rows){
  for(int j=0;j<rows;j++)tangentSeams.emplace_back(first+j*width,first+j*width+width-1);
 }
 void unwrap(float* uv)const{
  for(auto [first,width,rows,originU,originV]:charts){
   double along=originU;
   for(int j=0;j<rows;j++){
    int b=first+width*j;
    if(j){
     double d=0;
     for(int i=0;i<width;i++)d+=(V(verts[b+i])-V(verts[b+i-width])).length();
     along+=d/width;
    }
    double across=originV;
    for(int i=0;i<width;i++){
     if(i)across+=(V(verts[b+i])-V(verts[b+i-1])).length();
     uv[2*(b+i)]=along;uv[2*(b+i)+1]=across;
    }
   }
  }
  for(auto p:specified){uv[2*p.index]=p.u;uv[2*p.index+1]=p.v;}
 }
 struct Scope{Basis& dest;Basis old;Scope(Basis& d,Basis b):dest(d),old(d){dest=d*b;}~Scope(){dest=old;}};
 Scope local(Basis b){return Scope(root,b);}
 int point(V p){int i=verts.size();verts.emplace_back(root(p));return i;}
 void tri(int a,int b,int c,C col,int k){
  faces.push_back({a,b,c});colors.push_back({uint8_t(col>>16),uint8_t(col>>8),uint8_t(col)});kinds.push_back(k);
 }
 void quad(int a,int b,int c,int d,C col,int k){
  if(k==23&&b==a+1&&c==a+3&&d==a+2){
   // Crown hair is a tapering double strand. The last sample can be
   // thinner than one f32 step at the west pavement. Keep one coarse
   // hair's diameter along the previously transported cross section.
   V delta=V(verts[c])-V(verts[d]);
   if(delta.dot(delta)<.00013*.00013){
    V axis=(V(verts[b])-V(verts[a])).unit();
    V centre=mix(verts[c],verts[d],.5);
    verts[c]=centre+axis*.000076;
    verts[d]=centre-axis*.000076;
   }
  }
  tri(a,b,c,col,k);tri(a,c,d,col,k);
 }
 void patch(V a,V b,V c,V d,C col,int k){
  int n=point(a);point(b);point(c);point(d);quad(n,n+1,n+2,n+3,col,k);
  if(k==24||k==25){
   // Winding order is A B C D, distinct from two raster rows A B D C.
   double w=.5*((b-a).length()+(c-d).length());
   double h=.5*((d-a).length()+(c-b).length());
   double u=k==25?48.:0.;
   if(h>=w){rest(n,u,0);rest(n+1,u,w);rest(n+2,u+h,w);rest(n+3,u+h,0);}
   else{rest(n,u,0);rest(n+1,u+w,0);rest(n+2,u+w,h);rest(n+3,u,h);}
  }
 }
 void box(V p,V size,C c,int k=3){
  V a=X*(size.x*.5),b=Y*(size.y*.5),d=Z*(size.z*.5);
  for(int s:{-1,1}){
   V e=a*s,f=b*s,g=d*s;
   patch(p+e-f-g,p+e+f-g,p+e+f+g,p+e-f+g,c,k);
   patch(p+f-g-e,p+f+g-e,p+f+g+e,p+f-g+e,c,k);
   patch(p+g-e-f,p+g+e-f,p+g+e+f,p+g-e+f,c,k);
  }
 }
 void beam(V a,V b,double w,double h,C c=wood,int k=3){
  auto l=local(vertical(mix(a,b,.5),b-a));box({},{w,(b-a).length(),h},c,k);
 }
 template<class F>void surface(int n,int m,C c,int k,F eval,bool close=true,bool caps=false){
  bool poll=k==23&&n>=88&&m>=70;
  bool weave=k==10||k==21||k==22;
  bool split=close&&(k==24||k==25||weave||poll);
  int start=verts.size(),width=n+(!close||split);
  for(int j=0;j<=m;j++)for(int i=0;i<width;i++)point(eval(split&&i==n?0.:double(i)/n,double(j)/m));
  if(split&&(k==24||k==25))seam(start,width,m+1);
  if(k==25)chart(start,width,m+1,40.);
  if(k==24||weave)chart(start,width,m+1);
  if(poll&&binding())for(int j=0;j<=m;j++)for(int i=0;i<width;i++){
   int index=start+j*width+i;
   V d=V(verts[index])-root.o;
   rest(index,8+.13*tau*i/n,d.dot(root.j)/root.j.dot(root.j));
  }
  for(int j=0;j<m;j++)for(int i=0;i<n;i++){
   int a=start+j*width+i,b=start+j*width+(i+1)%width;
   quad(a,a+width,b+width,b,c,k);
  }
  // The distal ear, skull and muzzle rings are millimetre ellipses.
  // A fan from the rim loses triangles at distant street coordinates.
  // Use central vertices, retaining the seam and the anatomical UV tag.
  if(caps&&((k==23&&n==32&&m==24)||poll||(k==14&&n==48&&m==44))){
   for(int j:{0,m}){
    int a=start+j*width;
    V centre{};
    for(int i=0;i<n;i++)centre=centre+V(verts[a+i])*(1./n);
    int mid=verts.size();verts.emplace_back(centre);
    if(poll&&binding())rest(mid,8+.13*pi,(centre-root.o).dot(root.j)/root.j.dot(root.j)+(j?.006:-.006));
    for(int i=0;i<n;i++){
     int f=a+i,b=a+(i+1)%n;
     if(j==0)tri(mid,f,b,c,k);else tri(mid,b,f,c,k);
    }
   }
  }else if(caps){
   for(int i=1;i<n-1;i++){
    tri(start,start+i,start+i+1,c,k);
    int a=start+m*width;tri(a,a+i+1,a+i,c,k);
   }
  }
 }
 void loft(initializer_list<Ring> rings,C c,int k=10,int n=16,double wrinkle=0,double seed=0){
  surface(n,rings.size()-1,c,k,[&](double u,double v){
   auto r=rings.begin()[lround(v*(rings.size()-1))];double a=tau*u;
   double dr=wrinkle*(.6*sin(6*a+seed+v*4)+.4*sin(9*a+v*15+seed));
   return V{r.x+(r.rx+dr)*cos(a),r.y,r.z+(r.rz+dr)*sin(a)};
  },true,true);
 }
 void oval(V p,V r,C c,int k=10,int n=12,int m=8){
  bool small=k==14||k==31||(k==19&&n==6&&m==4)||(k==12&&min({r.x,r.y,r.z})<.008);
  bool stud=k==24&&min({r.x,r.y,r.z})<.0005;
  surface(n,m-1,c,k,[&](double u,double v){
   double a=u*tau,b=(v-.5)*(pi-(stud?.766:small?.383:.18));
   return p+V{r.x*cos(a)*cos(b),r.y*sin(b),r.z*sin(a)*cos(b)};
  },true,true);
 }
 void rod(V a,V b,double r,C c,int k=5,int n=8,double r2=-1){
  auto l=local(vertical(a,b-a));loft({{0,r,r},{(b-a).length(),r2<0?r:r2,r2<0?r:r2}},c,k,n);
 }
 void cord(initializer_list<V> p,double r,C c=hemp,int k=15,int n=6){
  for(auto i=p.begin()+1;i!=p.end();i++)rod(i[-1],*i,r,c,k,n);
 }
 // Continuous circular cross section swept along a sampled curve.
 template<class F>void sweep(int steps,double r,C c,int k,F curve,int n=7,V ref=Z,double endScale=1){
  Basis b;surface(n,steps,c,k,[&](double u,double v){
   if(u==0)b=vertical(curve(v),curve(sat(v+.0001))-curve(sat(v-.0001)),ref);
   return b({cos(tau*u)*r*(1+v*(endScale-1)),0,sin(tau*u)*r*(1+v*(endScale-1))});
  },true,true);
 }
 void finish(){
  normals.assign(verts.size(),V{});
  for(auto f:faces){
   V a=verts[f.a],b=verts[f.b],c=verts[f.c];
   V n=(b-a).cross(c-a);
   for(auto i:{f.a,f.b,f.c})normals[i]=V(normals[i])+n;
  }
  // One-ring area filter only on continuous hide and shirt panels.
  // Never mix normals across buckles, cuffs or other garment boundaries.
  for(auto [first,count,begin,length]:polished){
   vector<Point> sum(count,V{});
   for(int j=begin;j<begin+length;j++){
    auto [a,b,c]=faces[j];
    V v=V(normals[a])+V(normals[b])+V(normals[c]);
    for(int k:{a,b,c})sum[k-first]=V(sum[k-first])+v;
   }
   for(int j=0;j<count;j++){
    V p=normals[first+j],q=sum[j];
    if(p.dot(q)>0)normals[first+j]=p+q.unit()*(p.length()*2.4);
   }
  }
  for(auto [a,b]:tangentSeams){
   V v=V(normals[a])+V(normals[b]);
   if(v.dot(v)>1.e-23)normals[a]=normals[b]=v;
  }
  for(auto &p:normals)p=V(p).unit();
 }
};
inline double ground(double z){return clamp(-z,0.,76.)*.15+clamp(-z-76,0.,64.)*.065+max(-z-140.,0.)*.03;}
#include "weave.hpp"
// Bake the filtered yarn response into the contract's per-face reflectance.
// The rectangular parametric domain is stitched to the animated garment.
void fabric(Mesh&m,int n,int rows,double width,double length,living_fibres::Cloth type,double seed,C c,bool capped=false){
 int begin=int(m.faces.size())-2*n*rows-(capped?2*(n-2):0);
 for(int j=0;j<rows;j++)for(int i=0;i<n;i++){
  double dx=width/n,dy=length/rows;
  auto swatch=living_fibres::yarn(type,dx*(i+.5),dy*(j+.5),dx,dy,seed);
  C col=tint(c,type==living_fibres::flax?swatch.tone:1.+.31*(swatch.tone-1.));
  RGB rgb{uint8_t(col>>16),uint8_t(col>>8),uint8_t(col)};
  m.colors[begin+2*(i+j*n)]=m.colors[begin+2*(i+j*n)+1]=rgb;
 }
}
