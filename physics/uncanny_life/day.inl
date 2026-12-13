#pragma once
// In day/transport.inl after leather.inl. Input frame: director internal ENU.
// Rest convention: nonnegative metric u, negated on mirrored k23 body UV.
#include "life.cuh"
RT_DEVICE V dayLife28(Hit h,V g,float fp,mat1848::Surface &s){
 float3 N=toWorld(g);
 float3 T=life28::project(toWorld(h.axis?decodeUnit(h.axis):(h.k==23?X:-Z)),N);
 float3 B=life28::wedge(toWorld(h.n),T);
 // Authored portrait and poll surfaces advance vertically before +u;
 // the body field is mirrored on the opposite flank.
 float sign=h.k==23?(h.u<0?-1.f:1.f):-1.f;
 mat1848::Plane q={T,mat1848::scale(B,sign),fabsf(h.u),h.v};
 float3 strand;
 life28::shade(h.k,s,q,fp,h.axis!=0,strand);
 return internal(strand);
}
// Return an additive change to the unit-beam, cosine-weighted diffuse term.
// Use a local random stream so adding the skin probe changes no other rays.
RT_DEVICE V diffuse28(V p,V g,V n,V light,V diff,float localNL,float fp,U rng28){
 if(fp>=.0035f)return V(0);
 rng28^=0xade83517u;
 float sample0=rand1(rng28),sample1=rand1(rng28),phi=tau*rand1(rng28);
 auto disk=life28::sampleSkin(diff,sample0,sample1);
 V a=unit(cross(fabsf(g.z)<.96f?Z:X,g)),b=cross(g,a);
 V src=p+g*.0045f+(a*cosf(phi)+b*sinf(phi))*disk.radius;
 Hit h=trace(src,-g,.009f);
 if(h.k!=14||h.d>=.009f||fabsf(dot(h.n,g))<.59f)return V(0);
 V nn=dot(h.n,g)<0?-h.n:h.n;
 float nl=sat(dot(nn,light));
 if(nl>0&&blocked(src-g*h.d+nn*.00031f,light,750))nl=0;
 return diff*V(disk.weight)*((nl-localNL)*.49f*(1-mat1848::ramp(.0011f,.0035f,fp)));
}
