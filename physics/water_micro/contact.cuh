#pragma once
#include "micro.cuh"
namespace wm26 {
// Opt-in contact geometry for upright members absent from the 25 cm hull
// band. Do not layer this over #03's two existing paddle-log menisci.
struct Wall {float d,nx,nz;};
__device__ __forceinline__ Wall boxWall(float x,float z,float hx,float hz){
 float a=copysignf(fmaxf(0,fabsf(x)-hx),x),b=copysignf(fmaxf(0,fabsf(z)-hz),z);
 float d=sqrtf(a*a+b*b);
 float s=1/fmaxf(d,1e-8f);
 return {d,s*a,s*b};
}
__device__ __forceinline__ void wallLip(Wall wall,float fp,float cosTheta,float4& q){
 if(wall.d>.034f||fp>.009f)return;
 Lip m=meniscus(wall.d,fp,cosTheta);
 float f=ramp(.009f,.002f,fp)*ramp(.034f,.024f,wall.d);
 q.x+=f*m.height;q.y+=f*wall.nx*m.slope;q.z+=f*wall.nz*m.slope;
}
// locked angle assembly. At fixed Y, radial arms cut the water
// in a rectangle with a secant correction for their rake.
__device__ __forceinline__ bool armLip(float3 p,float fp,float4& q){
 float dx=p.x-29.5f,dz=fabsf(p.z-12)-5.88f;
 if(fp>.009f||fabsf(dx)>.999f||fabsf(fabsf(dz)-.91f)>.119f)return false;
 float a=(dx<0?264.6f:284.6f)*(tau/360.f);
 float sn=sinf(a),cs=cosf(a);
 float axis=dx-(q.x-3.76f)*cs/sn;
 float z=dz-copysignf(.91f,dz);
 Wall post=boxWall(axis,z,.071f/fabsf(sn),.0765f);
 if(post.d>.034f||post.d<=0)return false;
 post.nz*=copysignf(1.f,p.z-12);
 float blade=fabsf(axis+.119f/sn)-.049f/fabsf(sn);
 if(blade<=post.d)return false;
 // Use nearest contact, with continuous crossover to the float.
 float coverage=ramp(0,.015f,blade-post.d);
 float4 lip={};
 wallLip(post,fp,.70f+.14f*grain(p.x*54,p.z*54,133),lip);
 q.x+=lip.x*coverage;q.y+=lip.y*coverage;q.z+=lip.z*coverage;
 return true;
}
} // wm26
