#pragma once
// A path sees the same moving world on every segment, including shadow rays.
// The ray-generation program owns one unique clock slot per active thread.
RT_DEVICE U clockIndex(){
 auto id=optixGetLaunchIndex();
 return id.x+id.y*optixGetLaunchDimensions().x;
}
RT_DEVICE float shutterTime(){
 return sc.clockSlots?sc.clockSlots[clockIndex()]:.5f;
}
struct MotionHit {Tri face;V smooth;};
RT_DEVICE V interpolateKnot(const V* v,int i,int stride,float t){
 return mix(v[i],v[i+stride],t);
}
__device__ __noinline__ MotionHit deform(const Tri* start,const MovingMesh* m,U face,float2 bary){
 float t=fminf(1.f,fmaxf(0,optixGetRayTime()))*(m->count-1);
 int lo=min(int(t),m->count-2);
 float u=t-lo;
 uint3 f=m->index[face];
 int stride=m->vertices,base=stride*lo;
 const V *v=m->positions+base;
 Tri triangle=start[face];
 triangle.a=interpolateKnot(v,f.x,stride,u);
 triangle.b=interpolateKnot(v,f.y,stride,u);
 triangle.c=interpolateKnot(v,f.z,stride,u);
 V normal=0;
 if(m->normals){
   auto n=m->normals+base;
   normal=interpolateKnot(n,f.x,stride,u)*(1-bary.x-bary.y)+
          interpolateKnot(n,f.y,stride,u)*bary.x+interpolateKnot(n,f.z,stride,u)*bary.y;
 }
 return {triangle,normal};
}
