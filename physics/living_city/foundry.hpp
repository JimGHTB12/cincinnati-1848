#pragma once
#include "mesh.hpp"
#include <stdexcept>
namespace tack08 {
// A single forged driving cheek in millimetres. Reconstruct the continuous
// bevels where the two eyes, shoulder, web and pierced shank run together.
// The surface net is built once at startup and shared by the ten pivots.
struct Pattern{
 vector<V> points;
 vector<Face> faces;
 static double join(double a,double b,double r){
  double d=max(0.,r-abs(a-b));
  return min(a,b)-d*d/(4*r);
 }
 static double box(double x,double y,double w,double h,double r){
  x=abs(x)-w+r;y=abs(y)-h+r;
  return hypot(max(0.,x),max(0.,y))+min(0.,max(x,y))-r;
 }
 static double field(V p){
  double x=p.x,y=p.y,z=p.z;
  // A little more mass where the cheeks carry the axle. The rim is
  // sectioned with a generous radius for reflected highlights.
  double wheel=hypot(x*.985,y)-32.07;
  double eye=hypot(x*.797,y-55.)-13.5;
  double edge=join(abs(wheel)-3.01,abs(eye)-2.418,3.23);
  double web=box(x,y-17.2,5.48+.00257*pow(y-19.,2),24.2,2.93);
  if(abs(y-17.2)>34.)web=abs(y-17.2)-24.2;
  double drop=box(x,y+43.2,7.29+.00127*(y+66.)*(y+66.),48.16,5.37);
  double blank=join(join(edge,web,4.81),drop,4.98);
  // Two oblong slots punch through the continuous bridge below the pin.
  double aperture=min(box(x,y+30.8,3.754,17.37,3.721),box(x,y+70.5,3.975,16.8,3.961));
  blank=-join(-blank,aperture,.89);
  double thickness=2.61+.487*exp(-pow((y+17.)/58.,2))+.26*cos(x*.122);
  double bevel=1.59;
  double s=blank+bevel,h=abs(z)-thickness+bevel;
  double rim=hypot(max(s,0.),max(h,0.))+min(0.,max(s,h))-bevel;
  double pin=(sqrt(pow(x/11.84,2)+pow(y/10.32,2)+pow((z-2.9)/7.22,2))-1.)*8.;
  return join(rim,pin,2.126);
 }
 static V gradient(V p){
  constexpr double eps=.068;
  return V{field(p+X*eps)-field(p-X*eps),field(p+Y*eps)-field(p-Y*eps),field(p+Z*eps)-field(p-Z*eps)}.unit();
 }
 Pattern(){
  constexpr double h=1.234;
  constexpr int nx=69,ny=140,nz=20,row=nx,layer=nx*ny;
  constexpr int total=nx*ny*nz,step[]={1,row,layer};
  auto pos=[&](int ix){return V{h*(ix%nx)-41.64,h*(ix/nx%ny)-96.037,h*(ix/layer)-9.318};};
  vector<float> values(total);
  vector<int> token(total,-1);
  for(int i=0;i<total;i++)values[i]=field(pos(i));
  for(int k=0;k<nz-1;k++)for(int j=0;j<ny-1;j++)for(int i=0;i<nx-1;i++){
   int a=k*layer+j*row+i;
   V sum{};int n=0;
   for(int d=0;d<3;d++)for(int u=0;u<2;u++)for(int v=0;v<2;v++){
    int b=a+step[(d+1)%3]*u+step[(d+2)%3]*v,c=b+step[d];
    if((values[b]>=0)==(values[c]>=0))continue;
    double f=values[b]/(values[b]-values[c]);
    sum=sum+mix(pos(b),pos(c),f);n++;
   }
   if(n==0)continue;
   token[a]=points.size();
   V p=sum*(1./n);
   points.push_back(p);
  }
  vector<vector<int>> links(points.size());
  for(int k=1;k<nz-1;k++)for(int j=1;j<ny-1;j++)for(int i=1;i<nx-1;i++){
   int o=k*layer+j*row+i;
   for(int d=0;d<3;d++){
    if((values[o]>=0)==(values[o+step[d]]>=0))continue;
    int x=step[(d+1)%3],y=step[(d+2)%3];
    int a=token[o],b=token[o-x],c=token[o-x-y],e=token[o-y];
    if(min({a,b,c,e})<0)throw runtime_error("bad surface net");
    if(values[o]>0)swap(b,e);
    for(auto p:{pair<int,int>{a,b},{b,c},{c,e},{e,a}})links[p.first].push_back(p.second);
    if((points[a]-points[c]).length()>(points[b]-points[e]).length()){
     faces.push_back({a,b,e});faces.push_back({b,c,e});
    }else{
     faces.push_back({a,b,c});faces.push_back({a,c,e});
    }
   }
  }
  for(int it=0;it<5;it++){
   auto old=points;
   for(size_t i=0;i<points.size();i++){
    V p=old[i],mean{};
    for(int j:links[i])mean=mean+old[j];
    if(links[i].empty())throw runtime_error("disconnected forging");
    p=mix(p,mean*(1./links[i].size()),.432);
    points[i]=p-gradient(p)*(.71*field(p));
   }
  }
  for(V&p:points)p=p*.001;
 }
 static const Pattern& cast(){static const Pattern casting;return casting;}
};
}
