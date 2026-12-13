#pragma once
#include "common.h"
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <cstdio>
#include <map>
using namespace std;
struct M {U c,k; M(U col=0xffffff,U kind=MATTE):c(col),k(kind){}};
struct Frame{
 V p=0,u=X,v=Y,w=Z;
 V dir(V a)const{return u*a.x+v*a.y+w*a.z;}
 V operator()(V a)const{return p+dir(a);}
 Frame operator*(Frame b)const{return {(*this)(b.p),dir(b.u),dir(b.v),dir(b.w)};}
};
Frame turn(V p,float a=0){return {p,pol(a),pol(a+pi/2),Z};}
struct Mesh{vector<Tri> t;Frame placement;};
Mesh city,live;Mesh *mesh=&city;Frame F;
struct Local{Frame old; Local(Frame f){old=F;F=F*f;} ~Local(){F=old;}};
mt19937 gen(18480924);
float R(float a=0,float b=1){return a+(b-a)*(gen()/4294967296.f);}
int I(int n){return min(int(R()*n),n-1);}
template<class T> T pick(initializer_list<T> list){return *(list.begin()+I(list.size()));}
U tint(U c,float f){U r=0;for(int i=0;i<24;i+=8)r|=U(min(255.f,((c>>i)&255)*f))<<i;return r;}
M var(M m,float lo=.86,float hi=1.13){return {tint(m.c,R(lo,hi)),m.k};}
void tri(V a,V b,V c,M m,float2 i={},float2 j={},float2 k={}){
 mesh->t.push_back({F(a),F(b),F(c),m.c,m.k,{i,j,k}});
}
void quad(V a,V b,V c,V d,M m){tri(a,b,c,m);tri(a,c,d,m);}
void panel(V p,V u,V v,M m){quad(p,p+u,p+u+v,p+v,m);}
void block(V p,V a,V b,V c,M m){
 p=p-(a+b+c)*.5f;
 panel(p,a,b,m);panel(p+c,b,a,m);panel(p,b,c,m);panel(p+a,c,b,m);panel(p,c,a,m);panel(p+b,a,c,m);
}
void box(V p,V d,M m){block(p,X*d.x,Y*d.y,Z*d.z,m);}
void bx(float x,float y,float z,float w,float d,float h,M m){box({x,y,z},{w,d,h},m);}
void beam(V p,V q,float w,float d,M m,V axis=Z){
 V u=unit(q-p);if(fabs(dot(axis,u))>.999)axis=X;
 V v=unit(cross(u,axis));block((p+q)*.5,q-p,v*w,cross(v,u)*d,m);
}
void rod(V a,V b,float r,M m,int n=8,float r2=-1,bool cap=true){
 V d=unit(b-a),u=unit(cross(d,abs(d.z)>.99?Y:Z)),v=cross(d,u);
 if(r2<0)r2=r;
 V last=u;
 for(int i=1;i<=n;i++){
 float t=tau*i/n;V e=u*cosf(t)+v*sinf(t);
 quad(a+last*r,a+e*r,b+e*r2,b+last*r2,m);
 if(cap){tri(a,a+last*r,a+e*r,m);tri(b,b+e*r2,b+last*r2,m);}last=e;}
}
void ball(V p,V s,M m,int n=10,int h=6){
 for(int j=0;j<h;j++){
 float a=pi*(float(j)/h-.5),b=a+pi/h;
 V u=X;for(int i=1;i<=n;i++){
 V v=pol(tau*i/n);
 quad(p+s*(u*cosf(a)+Z*sinf(a)),p+s*(v*cosf(a)+Z*sinf(a)),p+s*(v*cosf(b)+Z*sinf(b)),p+s*(u*cosf(b)+Z*sinf(b)),m);u=v;}}
}
void ring(V p,V u,V v,float r,M m,int n=32,int g=6,float start=0,float end=tau){
 V last=p+u*cosf(start)+v*sinf(start);for(int i=1;i<=n;i++){float t=mix(start,end,float(i)/n);V q=p+u*cosf(t)+v*sinf(t);rod(last,q,r,m,g,-1,false);last=q;}
}
void line(V a,V b,float sag,float r,M m,int n=16){
 V p=a;for(int i=1;i<=n;i++){float q=float(i)/n;V v=mix(a,b,q)-Z*(4*q*(1-q)*sag);rod(p,v,r,m,5,-1,false);p=v;}
}
const M iron(0x302c26,IRON),black(0x1b1b18,IRON),wood(0x775238,TIMBER),oak(0x94714c,TIMBER),white(0xe7dfc7,PAINT),rope(0x927951,ROPE),gold(0xba8d42,BRASS),glass(0x243238,GLASS),dark(0x281e17,TIMBER),red(0x73311f,PAINT);
