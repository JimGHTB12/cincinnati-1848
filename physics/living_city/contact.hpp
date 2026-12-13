#pragma once
#include "mesh.hpp"
// Millimetre DEM raster supplied by terrain_levee/contact.py, 64 samples / m.
// Keep this pointer thread-local; Python owns the memory-mapped grid.
namespace support {
inline thread_local const int8_t* grid=nullptr;
inline thread_local const int8_t* street=nullptr;
constexpr int side=64,W=182*side+1,H=135*side+1;
double patch(double x,double z,double radius=.055){
 int i=nearbyint((x+81)*side),j=nearbyint(-z*side);
 if(z<-480.){
  if(!street)return ground(z)+.011;
  int a=nearbyint((x+336)*64),b=nearbyint((-z-526)*64);
  if(a<6||b<6||a>20858||b>1530)return ground(z)+.011;
  int d=street[b*20865+a];
  for(int u:{-2,0,2})for(int v:{-1,1})
   d=max(d,int(street[(b+v)*20865+a+u]));
  return ground(z)+.001*d;
 }
 if(!grid)return ground(z)+.011;
 if((x+81)*side<0||(x+81)*side>=W||-z*side<0||-z*side>=H)return ground(z);
 i=clamp(i,0,W-1);j=clamp(j,0,H-1);
 auto raw=[&](int u,int v){return double(grid[clamp(j+v,0,H-1)*W+clamp(i+u,0,W-1)])*.001;};
 double offset=raw(0,0);
 for(int k=0;k<8;k++)offset=max(offset,raw(nearbyint(cos(pi*.25*k)*radius*side),nearbyint(sin(pi*.25*k)*radius*side)));
 return ground(z)+offset;
}
// Lower hull of a rolling iron tire. Empty joints are bridged by the tread.
double hub(double x,double z,double r){
 double h=-100;
 for(int i=-8;i<=8;i++){
  double dx=i/64.;
  h=max(h,patch(x+dx,z,.024)+sqrt(r*r-dx*dx));
 }
 return h;
}
}
