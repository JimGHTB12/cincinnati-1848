// module modal response and GEN WORTH wind, sampled in place at module's
// own sockets. Frame and pigment order never depend on shutter time.
#include "canopy.hpp"
using namespace life;
// Store the spatial part of the response once, with no C++ process globals.
struct Shape { double h[3],hem[3];int side,pin; };
static_assert(sizeof(Shape)==56);
extern "C" void bind46(const Point* rest,int n,const double* b,Shape* table){
 for(int i=0;i<n;i++){
  double u=(rest[i].x-b[0])/(b[1]-b[0]),v=(rest[i].z-b[2])/(b[3]-b[2]);
  auto& a=table[i];
  double s=smooth((v-.039)/.127);
  a.pin=s==0;
  a.side=u>.505;
  double across=std::clamp((u-(a.side?.505:.012))/(a.side?.482:.493),0.,1.);
  double lock=sin(.5*tau*across),q=lock*lock*s;
  for(int j=0;j<3;j++){
   a.h[j]=q*sin(.5*tau*(j+1)*v);
   a.hem[j]=q*smooth((v-.85)/.15)*(j==0?1.:sin((j==1?52:81)*u));
  }
 }
}
extern "C" void panel46(double t,Point* v,int n,const double* bounds,const Shape* table){
 Canopy c(bounds[0],bounds[1],bounds[2],bounds[3],t);
 for(int i=0;i<n;i++){
  auto& a=table[i];
  if(a.pin)continue;
  auto w=c.mode[a.side];
  double h=0,hem=0;
  for(int j=0;j<3;j++){h+=a.h[j]*w[j];hem+=a.hem[j]*w[j];}
  v[i].y+=float(h+.32*hem);
  v[i].z+=float(.28*h+hem);
 }
}
extern "C" void flags46(double t,const double* origins,int n,Point* v){
 // Integrate each of 11 weft lines once across its 42 intervals.
 for(int i=0;i<n;i++){
  P socket{origins[3*i],origins[3*i+1],origins[3*i+2]};
  double length=1.87+.15*sin(i);
  P edge[11];for(auto& p:edge)p=socket;
  for(int j=0;j<=42;j++){
   double q=(j-.5)/42.,tr=t-length*q/1.38;
   P w=Wind{}(socket,tr);
   double gust=w.len(),a=5.15*tr+i*1.91;
   for(int k=0;k<=10;k++){
    double r=.1*k-.5,b=a+.31*r;
    double lateral=atan2(w.x,w.z)+q*(.21*sin(b)+.083*sin(2.29*b+r));
    double sag=atan2(.68,1.25*gust*gust)+q*.16*sin(b-.71)+.12*std::exp(-8*q);
    if(j)edge[k]=edge[k]+P{sin(lateral)*cos(sag),-sin(sag),cos(lateral)*cos(sag)}*(length/42);
    P p=edge[k]+P{0,.562*r*(1-.983*j/42.),0};
    *v++={float(p.x),float(p.y),float(p.z)};
   }
  }
 }
}
