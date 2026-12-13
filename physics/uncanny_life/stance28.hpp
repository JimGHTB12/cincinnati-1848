#pragma once
// Two planted feet on uneven paving. Solve the hip pair together. No
// change to either ankle, boot roll, belt line, upper body or hand targets.
namespace stance28 {
struct Leg{V hip,foot;double bend,slope;Basis turn;};
inline double high(double a,double b,double span){
 double d=abs(a-b);
 return max(a,b)+(d<span?.25*(span-d)*(span-d)/span:0.);
}
inline void seat(Leg* l){
 constexpr double radius=.091,reach=.8865; // leave just under 9 degrees at full extension
 auto excess=[](V h,V f){
  V d=h-f;
  return d.y-sqrt(max(0.,reach*reach-d.x*d.x-d.z*d.z));
 };
 V centre=(l[0].hip+l[1].hip)*.5;
 V axis=(l[1].hip-l[0].hip).unit()*radius;
 // Rotate about the walk axis as the lower foot takes weight. The trochanter
 // separation remains fixed while the belt can ride higher on the uphill side.
 double e0=excess(centre-axis,l[0].foot),e1=excess(centre+axis,l[1].foot);
 double tilt=.5*(high(e0,0.,.025)-high(e1,0.,.025));
 axis.y+=.017*tanh(tilt/.017);
 axis.z=sqrt(max(0.,radius*radius-axis.x*axis.x-axis.y*axis.y));
 double a=excess(centre-axis,l[0].foot),b=excess(centre+axis,l[1].foot);
 centre.y-=high(0.,high(a,b,.010),.024);
 l[0].hip=centre-axis;l[1].hip=centre+axis;
}
}
