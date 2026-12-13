#pragma once
// Uses R3B's metre-space V, Basis and unit-frame math.
namespace fifty {
struct Q {
 double w=1; V v{};
 Q operator*(Q b) const {return {w*b.w-v.dot(b.v),v*b.w+b.v*w+v.cross(b.v)};}
 Q operator*(double a) const {return {w*a,v*a};}
 Q operator+(Q b) const {return {w+b.w,v+b.v};}
 double dot(Q b) const {return w*b.w+v.dot(b.v);}
 Q inv() const {return {w,v*(-1)};}
 V rot(V p) const {V d=v.cross(p)*2;return p+d*w+v.cross(d);}
 static Q align(V a,V b){
  a=a.unit();b=b.unit();double w=1+a.dot(b);
  if(w<1e-9)return {0,a.cross(abs(a.y)<.9?Y:X).unit()};
  return Q{w,a.cross(b)}*(1/sqrt(2*w));
 }
 static Q frame(Basis b){
  Q x=align(X,b.i); V y=x.rot(Y);
  if(y.dot(b.j)<-1+1e-8)return Q{0,b.i}*x;
  return align(y,b.j)*x;
 }
};
struct DQ{
 Q r,d;
 static DQ rigid(Q q,V t){return {q,(Q{0,t}*q)*.5};}
 static DQ bone(V a,V b,V u,V v){
  Q q=Q::align(b-a,v-u);
  return rigid(q,(u+v)*.5-q.rot((a+b)*.5));
 }
 DQ blend(DQ b,double f)const{
  if(f<=0)return *this;
  if(f>=1)return b;
  double s=r.dot(b.r)<0?-f:f;
  Q a=r*(1-f)+b.r*s,h=d*(1-f)+b.d*s;
  double l=1/sqrt(a.dot(a));a=a*l;h=h*l;
  return {a,h+a*(-a.dot(h))};
 }
 V operator()(V p)const{return r.rot(p)+(d*r.inv()).v*2;}
};
inline V localPoint(Basis b,V p){V d=p-b.o;return V{d.dot(b.i),d.dot(b.j),d.dot(b.k)}*(1/b.i.dot(b.i));}
}
