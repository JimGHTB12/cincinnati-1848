#pragma once
#include <cuda_runtime.h>
#include <optix.h>
#include <cmath>
using U=unsigned;
#define HD __host__ __device__ inline
constexpr float pi=3.141592653589793f, tau=2*pi;
struct V {
 float x,y,z;
 V()=default;
 HD constexpr V(float a):x(a),y(a),z(a){}
 HD constexpr V(float a,float b,float c):x(a),y(b),z(c){}
 HD V(float3 a):x(a.x),y(a.y),z(a.z){}
 HD operator float3()const{return make_float3(x,y,z);}
 HD V operator+(V a)const{return {x+a.x,y+a.y,z+a.z};}
 HD V operator-(V a)const{return {x-a.x,y-a.y,z-a.z};}
 HD V operator-()const{return {-x,-y,-z};}
 HD V operator*(V a)const{return {x*a.x,y*a.y,z*a.z};}
 HD V operator*(float a)const{return {x*a,y*a,z*a};}
 HD V operator/(float a)const{return *this*(1/a);}
 HD void operator+=(V a){*this=*this+a;}
 HD void operator*=(V a){*this=*this*a;}
 HD void operator*=(float a){*this=*this*a;}
};
HD V operator*(float a,V v){return v*a;}
HD float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
HD V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
HD float len(V v){return sqrtf(dot(v,v));}
HD V unit(V v){return v/sqrtf(fmaxf(1e-24f,dot(v,v)));}
HD V pol(float a){return {cosf(a),sinf(a),0};}
HD float sat(float x){return fminf(fmaxf(x,0),1);}
HD float sq(float x){return x*x;}
HD float S(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
template<class T> HD T mix(T a,T b,float t){return a+(b-a)*t;}
HD U hash32(U x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
HD float rnd(U x){return hash32(x)*2.32830643654e-10f;}
#ifdef __CUDA_ARCH__
static __device__ constexpr V X(1,0,0),Y(0,1,0),Z(0,0,1);
#else
constexpr V X(1,0,0),Y(0,1,0),Z(0,0,1);
#endif
enum K {MATTE,BRICK,STONE,TIMBER,PAINT,IRON,GLASS,SHINGLE,GROUND,LEAF,CLOTH,LETTER,BRASS,FIELD,SKIN,ROPE,PLASTER,COAL,PLANK,DIRT,SLATE};
struct Tri { V a,b,c; U color,kind; float2 uv[3];};
struct Cam {V eye,aim;float width,focus,aperture,roll;};
struct Plume {V origin,dir; float scale,opacity,phase;int type;};
struct Guide {V light,normal,tint;float z,noise;};
struct Pilot {float mean,var,indirect,edge;};
struct MovingMesh {
 const V *positions,*normals;const uint3 *index;int vertices,count;
};
constexpr U placementBase23=65536;
struct FibreData23 {
 const float4 *points;const float *axial;const U *starts;const uchar4 *pigment;
};
constexpr U maxPulses=8192;
struct OpticalPulse{ U pixel,sample,primary,kind,bounce,event;float rough;V p,signal; };
struct EventReport {U count;OpticalPulse rows[maxPulses];};
struct Scene {
 int sprayID,rooms;
 const MovingMesh *motion;
 float *clockSlots;
 float shutterStart,shutterScale;
 Pilot* pilot; const U *indices; U taskCount;
 OptixTraversableHandle world; Tri** data;
 V **normals;const void*atmo;const float4*river;
 Guide *filter;
 cudaTextureObject_t noise,wave[3],cloud,gas[2];
 V sun;Cam a,b; V *out; float time; int w,h,spp,offset,quality,nSmoke;
 float startAzimuth,endAzimuth,axisElevation; const U *net; const float4 *ocular; U key; int yawlID; V bow,port,up,origin;
 cudaTextureObject_t cloudIntegral; V skyOrigin,skyLight;
 Plume smoke[64];
 const U *placementTemplates,*placementSlots;
 const FibreData23 *fibres23;
 int returnMode,guideGlass;
 cudaTextureObject_t walkTable;
 EventReport *events;
 int restoreSlopes;
 const float4 *wind_fetch;
};
