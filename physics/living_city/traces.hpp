#pragma once
#include "mesh.hpp"
#include "ironwork.hpp"
namespace saddler {
// Sweep bevelled rectangular leather, with paler burnished edges, natural
// scuffing in strap space and small discrete flax saddle stitches.
template<class F>void strap(Mesh&m,F curve,double width,V outward,int count=22,double thickness=.007,bool sewn=true,C dye=0x432b20){
 constexpr int n=8, row=n+1;
 int base=m.verts.size();
 V p,side,up;
 for(int i=0;i<=count;i++){
  double u=double(i)/count;
  p=curve(u);
  V d=(curve(sat(u+.002))-curve(sat(u-.002))).unit();
  side=d.cross(outward).unit();
  up=side.cross(d);
  for(int j=0;j<=n;j++){
   double a=tau*(j%n+.5)/n;
   double x=copysign(abs(cos(a))>.65?.5:.403,cos(a));
   double y=copysign(abs(sin(a))>.65?.50:.335,sin(a));
   m.point(p+side*(x*width)+up*(y*thickness));
  }
  if(i==0)continue;
  int b=base+(i-1)*row;
  for(int j=0;j<n;j++){
   int l=b+j,r=b+j+1;
   double patina=.913+.098*rand01(i*13+7*j)+.049*cos(i*.7);
   if(j==3||j==7)patina*=1.52;
   m.quad(l,l+row,r+row,r,tint(dye,patina),24);
  }
 }
 m.chart(base,row,count+1);
 m.seam(base,row,count+1);
 if(!sewn)return;
 for(int i=0;i<count*2;i++){
  double u=(i+.5)/(2*count);
  V a=curve(u-.13/count),b=curve(u+.13/count),d=(b-a).unit();
  side=d.cross(outward).unit();up=side.cross(d);
  for(int s:{-1,1}){
   V offset=up*(.5*thickness+.00091)+side*(s*.328*width);
   V q=side*.00081;
   m.patch(a+offset-q,b+offset-q,b+offset+q,a+offset+q,tint(0xa78361,.746+.222*rand01(347+i*s)),22);
  }
 }
}
template<size_t K>V through(const array<V,K>& controls,double u){
 double a=sat(u)*(K-1);int j=min(int(a),int(K)-2);a-=j;
 auto c=[&](double V::* b){
  return spline(controls[max(0,j-1)].*b,controls[j].*b,controls[j+1].*b,controls[min(j+2,int(K)-1)].*b,a);
 };
 return {c(&V::x),c(&V::y),c(&V::z)};
}
void buckle(Mesh&m,V p,V along,double s,double width){
 tack08::clasp(m,p,along,Z*s,width);
}
}
#include "mount.hpp"
#include "bridle.hpp"
