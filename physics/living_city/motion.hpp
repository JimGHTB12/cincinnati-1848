#pragma once
// Optional in-process motion capture. All origins are in world metres.
// Three vector rows following an origin are the frame axes including scale.
// Suppress meshing while traversing the same actor path for measurements.
#include "mesh.hpp"
namespace socket08 {
constexpr int records=42,rows=36;
inline thread_local V* buffer=nullptr;
inline bool active(){return buffer!=nullptr;}
inline V* slot(int id){return buffer+id*rows;}
inline void axes(V* out,const Basis& f){
 out[0]=f.o;out[1]=f.i;out[2]=f.j;out[3]=f.k;
}
inline void arm(V* actor,int side,const Basis& frame,V shoulder,V elbow,V cuff,V wrist,
                V grip,double close,double point,double pressure=0.){
 V* v=actor+(side<0?16:26);
 axes(v,frame);
 v[4]=shoulder;v[5]=elbow;v[6]=cuff;v[7]=wrist;v[8]=grip;
 v[9]={close,point,pressure};
}
}
