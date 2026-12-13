#pragma once
#include <cmath>
#include <cstdint>
#ifdef __CUDACC__
#define HD49 __host__ __device__ inline
#else
#define HD49 inline
#endif
namespace human49 {
struct V {float x,y,z;};
HD49 V gray(float t){return {t,t,t};}
HD49 V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
HD49 V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
HD49 V operator-(V a){return {-a.x,-a.y,-a.z};}
HD49 V operator*(V a,V b){return {a.x*b.x,a.y*b.y,a.z*b.z};}
HD49 V operator*(V a,float b){return a*gray(b);}
HD49 V operator*(float b,V a){return a*b;}
HD49 V operator/(V a,float b){return a*(1.f/b);}
HD49 V& operator+=(V& a,V b){return a=a+b;}
HD49 float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
HD49 V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
HD49 float sq(float a){return a*a;}
HD49 float len(V a){return sqrtf(dot(a,a));}
HD49 V unit(V a){return a/fmaxf(1e-15f,len(a));}
HD49 V mix(V a,V b,float t){return a+(b-a)*t;}
HD49 float sat(float t){return fminf(1,fmaxf(0,t));}
HD49 float smooth(float a,float b,float t){float u=sat((t-a)/(b-a));return u*u*(3-2*u);}
HD49 float bell(float x){return expf(-x*x);}
HD49 unsigned hash49(unsigned x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;return x^(x>>16);}
struct Rand {unsigned seed; HD49 float operator()(){return (hash49(seed+=0x9e3779b9u)>>8)*5.96046448e-8f;} HD49 float sym(){return 2*(*this)()-1;}};
constexpr float pi=3.14159265f;
enum Material {Skin,Nail,Globe,Iris,Cornea,Tear,Hair,Wheel,Sleeve};
struct Tri {unsigned a,b,c;};
struct Vertex {V p,n,rest;float crease;};
enum Fiber {Scalp,Beard,Brow,Lash};
struct Segment {unsigned start, id; Fiber kind;};
struct Buffers {Vertex* vertex; Tri* tri; Material* mat; V* control; Segment* segment;};
struct Launch {unsigned long long world; Buffers buf; unsigned char* output; V eye,center,right,up; int size,spp,role;float age;V* sum;int offset;};
}
