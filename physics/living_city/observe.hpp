#pragma once
// Optional CPU-only motion measurements. No mutable simulation state.
#include "mesh.hpp"
namespace measured {
struct Actor {
 V centre;
 struct Limb{
  V hip,knee,ankle,heel,toe,shoulder,wrist,grip,bar,axis;
  V fingers[5][13][4],palm[16];
  double surfaces[2];
 } side[2];
 void foot(const Mesh&m,V hip,V knee,V ankle,int s){
  Limb& q=side[(s+1)/2];
  q.hip=hip;q.knee=knee;q.ankle=ankle;
  q.heel=m.root({-.0709,-.082,0});
  q.toe=m.root({.184,-.078,0});
  q.surfaces[0]=support::patch(q.heel.x,q.heel.z);
  q.surfaces[1]=support::patch(q.toe.x,q.toe.z);
 }
 void hand(const Mesh&m,int start,int s){
  Limb& q=side[(s+1)/2];
  q.wrist=m.root.o;
  q.grip=m.root({.003,.098,-.028*s});
  // Actual four opposing skin vertices per finger ring, not mathematical
  // joint axes. Include a sparse sample of the palmar and dorsal surfaces.
  for(int j=0;j<4;j++)for(int i=0;i<4;i++)
   q.palm[j*4+i]=m.verts[start+24*(5+4*j)+6*i];
  int digit=start+18*24;
  for(int k=0;k<5;k++){
   for(int j=0;j<13;j++)for(int i=0;i<4;i++)
    q.fingers[k][j][i]=m.verts[digit+8*j+2*i];
   digit+=13*8+4*4;
  }
 }
};
inline thread_local Actor* observer=nullptr;
}
