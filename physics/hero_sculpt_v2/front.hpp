#pragma once
// Call in the eye-line frame, preserving module's gaze, blink and speech.
namespace sculpt31 {
template<class H>
inline void front(Mesh&m,const H& h,C skin,C hair,bool cap,double nod,double yawAngle,EyeLine* aims){
 cranium(m,h,skin,cap,nod,yawAngle,aims);
 auto strand=[&](int n,double width,C color,auto point,V along){
  int begin=m.verts.size();
  for(int j=0;j<=n;j++){
   double u=j/double(n);V p=point(u),b=along*(width*(1-.79*u));
   m.point(p-b);m.point(p+b);
   int a=begin+j*2;
   if(j)m.quad(a-2,a-1,a+1,a,color,22);
  }
 };
 for(int side:{-1,1}){
  double s=side;
  for(int d:{-1,1})for(int j=0;j<(d>0?83:48);j++){
   double g=rand01(j+173*side+41*d);
   double u=.092+.848*(j+g)/(d>0?83.:48.);
   double z=s*(.0316+.00057*s*sin(h.q)+.00044*cos(h.q*.7)+.01462*(2.*u-1));
   Eyelid eye(h,z);
   double y=(d>0?eye.hi:eye.lo)+d*.00051;
   V p=cornea(h,eye,expression(h,h.at(z,y)),aims[side>0]);
   double len=(d>0?.00598:.00385)*(.53+.63*g)*sin(2.6*u+.12);
   strand(4,.000052+.000034*g,tint(hair,.66+g*.39),[&](double v){
    return p+X*(len*v-.000076-.00087*v*v)+Y*(d*len*(.88*v*v-.29*v))+Z*(len*(u-.1)*.36*s*v);
   },Z);
  }
  for(int j=0;j<258;j++){
   double g=rand01(71+j+side*19),w=rand01(13+j+side*37),f=(j+w)/258.;
   double z=.011+.038*f,y=.0116+.0021*h.alert*(1.-.64*f)+.005*sin(f*3.04)
      +(.0054-.0024*f)*(g-.5)-.002*f+.0014*s*sin(h.q);
   strand(4,.000093+.000099*w,tint(hair,.69+.68*g),[&](double v){
    double zz=s*(z+(.004+.004*w)*v),yy=y+v*(.0035-.007*f)+.00081*sin(pi*v);
    return expression(h,h.at(zz,yy))+X*(-.00013+.00042*v+.00074*sin(pi*v));
   },Y);
  }
 }
}
}
