#pragma once
#include "mesh.hpp"
namespace tack08 {
// A closed, rolled section with no gap, pinched poles or caps at the
// join. Normal to a nominal forging plane, projected on the local tangent.
template<class Curve>inline void closed(Mesh&m,Curve p,V normal,double radius,C dye,int k=12,int count=48,int n=10,double flatten=1.){
 int base=m.verts.size();
 auto wrap=[](int i,int count){return (i+count)%count;};
 bool strip=k==24;
 int stride=n+strip;
 for(int i=0;i<count+strip;i++){
  double u=double(i%count)/count;
  V at=p(u),t=(p(double(wrap(i+1,count))/count)-p(double(wrap(i-1,count))/count)).unit();
  V edge=t.cross(normal).unit(),face=edge.cross(t);
  double r=radius*(1.+.019*cos(5*tau*u+.46)+.011*sin(11*tau*u));
  for(int j=0;j<stride;j++){
   double angle=tau*(j%n)/n;
   m.point(at+edge*(r*cos(angle))+face*(r*flatten*sin(angle)));
  }
 }
 for(int i=0;i<count;i++)for(int j=0;j<n;j++){
  int a=base+i*stride,b=base+(strip?(i+1):((i+1)%count))*stride,l=(j+1)%stride;
  m.quad(a+j,b+j,b+l,a+l,tint(dye,.96+.033*sin(2*tau*i/count)+.037*rand01(i*211+j)),k);
 }
 if(strip){m.chart(base,stride,count+1);m.seam(base,stride,count+1);}
}
inline void loop(Mesh&m,V p,V u,V v,double r,C dye,int n=36){
 closed(m,[&](double x){return p+u*cos(tau*x)+v*sin(tau*x);},u.cross(v).unit(),r,dye,12,n,9);
}
inline void frame(Mesh&m,V p,V u,V v,double r,C dye,double f=.235){
 V normal=u.cross(v).unit();
 double ru=u.length(),rv=v.length(),radius=min(.92*min(ru,rv),max(min(ru,rv)*f,r+.00178));
 // Equal steps on each corner arc. The straight spans between them
 // are the working bars a tongue and keeper wrap around.
 closed(m,[&](double x){
  double q=x*4.;int part=min(3,int(q));
  double a=(part+(q-part)*12./11.)*.5*pi;
  double dx=part==0||part==3?1.:-1.,dy=part<2?1.:-1.;
  return p+u*(dx*(1.-radius/ru)+radius/ru*cos(a))+v*(dy*(1.-radius/rv)+radius/rv*sin(a));
 },normal,r,dye,12,48,10,.93);
}
inline void clasp(Mesh&m,V p,V along,V outside,double width){
 V h=along.unit(),w=outside.cross(h).unit(),n=h.cross(w);
 double radius=.00205+width*.031;
 V side=w*(.565*width),end=h*(.64*width);
 p=p+n*(.0038+radius+.041*width);
 frame(m,p,side,end,radius,0xb08a54);
 m.rod(p-end-side*.76,p-end+side*.76,radius*1.32,0x805731,12,14);
 m.sweep(12,radius*.69,0xac8450,12,[&](double u){
  return p+end*(u*1.98-1.)+n*(radius*(-.361+1.617*u+1.23*sin(pi*u)))+w*(u*.00083);
 },9,w,.79);
 loop(m,p-end,h*(radius*1.51),n*(radius*1.57),radius*.52,0x8d693e,24);
 for(int j=0;j<3;j++){
  V z=p-end*(1.48+j*.59)-n*(radius*.91);
  m.rod(z-n*.001,z+n*.00042,radius*.79,0x1a1411,24,12);
  closed(m,[&](double a){return z+n*.00053+w*(radius*cos(tau*a))+h*(radius*1.16*sin(tau*a));},n,radius*.16,0x573c2b,24,16,5);
 }
}
struct Mark{
 int vertex,face;
 explicit Mark(const Mesh&m):vertex(m.verts.size()),face(m.faces.size()){}
 void fittings(Mesh&m,V origin)const{
  if(!m.binding())return;
  // Separate local charts for each connected casting. A projection onto a
  // nearly edge-on global axis would turn the fine scratches into bands.
  const int size=int(m.verts.size())-vertex;
  vector<int> root(size,-1),population(size);
  vector<V> sum(size);
  auto find=[&](int i){while(i!=root[i]){root[i]=root[root[i]];i=root[i];}return i;};
  for(int j=face;j<int(m.faces.size());j++)if(m.kinds[j]==12){
   Face f=m.faces[j];
   int first=-1;
   for(int i:{f.a-vertex,f.b-vertex,f.c-vertex}){
    if(i<0)continue;
    if(root[i]<0)root[i]=i;
    if(first<0)first=find(i);else root[find(i)]=first;
   }
  }
  for(int i=0;i<size;i++)if(root[i]>=0){
   int r=find(i);sum[r]=sum[r]+V(m.verts[i+vertex]);population[r]++;
  }
  vector<uint8_t> done(size);
  for(int j=face;j<int(m.faces.size());j++)if(m.kinds[j]==12){
   Face f=m.faces[j];
   for(int i:{f.a,f.b,f.c}){
    if(i<vertex||done[i-vertex])continue;
    int r=find(i-vertex);
    V v=V(m.verts[i])-sum[r]*(1./population[r]);
    double x=v.dot(m.root.i)/m.root.i.dot(m.root.i);
    double y=v.dot(m.root.j)/m.root.j.dot(m.root.j);
    double z=v.dot(m.root.k)/m.root.k.dot(m.root.k);
    // Local metric phase remains fixed on a moving buckle. The transverse
    // coordinate carries the k12 label used by the shared alloy shader.
    double u=.895*x+.233*y-.38*z;
    m.rest(i,20.+clamp(u,-.499,.499),.936*y-.142*x+.322*z);
    done[i-vertex]=1;
   }
  }
 }
};
}
