#pragma once
namespace sculpt31 {
// Dress the short length passing through each fist and across its outer
// pads. Distance is signed material arc along the strand, in metres.
// No change to the release times, river path, chain state or landing.
struct Seat {
 V center;Basis palm;double opening,free,release;int sign;
 V route(V original,double distance,int lap=0)const{
  double u=abs(distance);
  if(u>=.277||free>=1.)return original;
  V x=palm.i.unit(),y=palm.j.unit(),z=palm.k.unit()*sign;
  V d=original-center;
  V raw{d.dot(x),d.dot(y),d.dot(z)};
  double s=distance<0?-1.:1.;
  // The cast hand grips a leading strand. Further folds of the same line
  // pass under the closed fingers next to the lead, in two staggered rows.
  double row=lap?1.+double((abs(lap)-1)%2):0.;
  double yy=lap?(lap>0?1.:-1.)*(.017+.025*((abs(lap)-1)/2)):0.;
  double zz=lap?-.049-.026*(row-1):0.;
  double slide=.055*opening;
  double across=s*min(.122,u);
  double follow=smooth((across-.023)/.035);
  double nip=exp(-pow((across+.031)/.027,2))*exp(-pow((release-.294)/.079,2));
  double clear=.027*follow*smooth((release-.352)/.113)*smooth((.672-release)/.18);
  V path{across,yy+.012*opening-.0036*nip+clear-.007*exp(-pow((across+.034)/.023,2)-pow((release-.459)/.086,2)),zz-slide};
  // Off the two ends of the grip, let the bight curve under the fingers
  // before turning toward the free catenary. Gate the return by both
  // measured position and signed arc, so two ends can depart the same way.
  double back=smooth((.076-s*raw.x)/.11);
  double depart=smooth((u-.074)/.086);
  path.z-=(.024+.058*back)*depart;
  path.y+=.018*depart;
  double join=smooth((u-.104)/.152);
  V p=mix(path,raw,join);
  // Palmar support plane keeps the return clear of the forearm and
  // the raised thumb. It fades off the ends of the phalanges.
  auto bound=[&](V v){
   double safe=smooth((u-.074)/.034);
   double inside=smooth((v.x+.118)/.056)*smooth((.149-v.x)/.059)
       *smooth((.13-v.y)/.064)*smooth((v.y+.224)/.073)*smooth((.19-v.z)/.105);
   v.z-=max(0.,v.z+.054)*inside*safe;
   return v;
  };
  p=bound(p);
  // As the thumb opens, the bight slides past the pads. Blend only after
  // exit, and leave all downstream stations in the original flight solver.
  p=mix(p,raw,free);
  return center+x*p.x+y*p.y+z*p.z;
 }
};
inline Seat seat(Basis p,int s,double opening=0.,double free=0.,double release=0.){
 return {p({.003,.098,-.028*s}),p,opening,free,release,s};
}
}
