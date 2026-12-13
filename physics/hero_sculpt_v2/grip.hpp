#pragma once
#include "skin.hpp"
#include "motion.hpp"
// Sculpted skin relief based on module's welded limit surface. Units mm.
namespace sculpt31 {

inline void rooftop(Mesh&m,double t){
 Motion action(t);
 auto root=m.local(pinion);
 hand::Sculpt sculpt;
 sculpt.pinch(t,action.turn,1.18*sin(1.9*t));
 skin(m,sculpt,{194,139,107},false,[&](int i,V p,V& hue){
  p=action.move(p);
  // The pads flatten against the measured supporting tooth plane.
  // Lateral roll-off beyond the cheeks conserves pulp volume.
  V local=roll(p,-action.alpha);
  double side=local.y<0?-1.:1.;
  if(abs(local.x)<12 && abs(local.z)<13 && abs(local.y)>8){
   double edge=max(0.,abs(local.x)-2.55);
   double margin=(side>0?19.325973:19.366855)+.045-.21*edge*edge;
   double d=margin-side*local.y;
   double compression=d>.34?d:d<-.34?0:pow(d+.34,2)/1.36;
   p=p+roll(Y*(side*compression),action.alpha);
   hue=hue+V{10,20,17}*sat(compression/.92);
  }
  // Exact material contacts on tooth crests of the measured #06 disc.
  // Move a neighborhood with each pinned pulp sample in the tangent plane.
  if(action.load>0 && abs(local.x)<12 && abs(local.y)<28){
   bool top=side>0;
   V tooth=top?V{-1.2735346337719893,18.683618473570604,4.955202019214629}
              :V{-.6448097148334083,-18.86346772973176,-4.39226287007332};
   tooth=roll(tooth,-.463*action.turn);
   V d=p-tooth;
   V shear=top?V{-.243,0,.066}:V{-.097,0,.381};
   p=p+roll(shear,action.alpha)*(action.load*exp(-d.dot(d)/6.));
   if(i==(top?32235:6334)){
    if(action.load==1.)p=tooth;
    else p=p+roll(Y*(side*.018*action.load),action.alpha);
   }
  }
  return p;
 });
 V wrist=action.move({162,-18,-27})*.001;
 V cuff=action.move({211,-33,-28})*.001;
 V elbow=cuff+V{.242,-.104,.048};
 auto fabric=[&](V a,V b,double rad,int kind,C col){
  auto basis=vertical(a,b-a);
  m.surface(76,72,col,kind,[&](double u,double v){
   double th=tau*u,dist=(b-a).length();
   double seam=bell28((cos(th)+1)/.045);
   double wave=sin(6*th+4*v)+.47*sin(13*th+2.73*v+.61*sin(th*3));
   double d=(v-.17-.078*sin(th*2+.4))/.136;
   double crease=bell28(d)-.82*bell28(1.5*(d-1.13));
   double fold=bell28((v-.035)/.025)-.55*bell28((v-.086)/.026);
   double r=rad+.0013*wave+.0012*seam+.0017*fold+
       (kind==21?.011*v+.0045*crease+.0024*sin(v*27+sin(th*4)+2*th):.001*crease);
   return basis({r*cos(th),v*dist+.0021*cos(th*3+v),r*.85*sin(th)});
  },true,false);
 };
 fabric(mix(wrist,cuff,.345),cuff,.036,22,0xd7c7ae);
 fabric(mix(wrist,cuff,.795),elbow,.048,21,0x37363a);
}
}
