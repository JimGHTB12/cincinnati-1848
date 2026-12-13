#pragma once
#if defined(__CUDACC_RTC__)
#define M48 __device__ __forceinline__
#elif defined(__CUDACC__)
#include <cuda_runtime.h>
#define M48 __host__ __device__ __forceinline__
#else
#include <cmath>
#define M48 inline
#endif

namespace mat1848 {
#if !defined(__CUDACC__) && !defined(__CUDACC_RTC__) && !defined(MAT1848_EXTERNAL_FLOAT3)
struct float3 {float x,y,z;};
#endif
// BEGIN shared
struct Surface {
    float3 albedo,normal,f0;
    float roughness,ao,metallic,wet,height;
};
struct Plane {float3 u,v; float x,y;};
struct Field {float value,dx,dy;};
M48 float3 rgb(float x,float y,float z){return float3{x,y,z};}
M48 float3 grey(float x){return rgb(x,x,x);}
M48 float3 add(float3 a,float3 b){return rgb(a.x+b.x,a.y+b.y,a.z+b.z);}
M48 float3 scale(float3 a,float t){return rgb(a.x*t,a.y*t,a.z*t);}
M48 float3 mul(float3 a,float3 b){return rgb(a.x*b.x,a.y*b.y,a.z*b.z);}
M48 float dp(float3 a,float3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
M48 float3 unit(float3 a){return scale(a,1.f/sqrtf(fmaxf(dp(a,a),1.e-20f)));}
M48 float sat(float a){return fminf(1.f,fmaxf(0.f,a));}
M48 float3 clamp3(float3 a){return rgb(sat(a.x),sat(a.y),sat(a.z));}
M48 float lerp1(float a,float b,float t){return a+t*(b-a);}
M48 float3 blend(float3 a,float3 b,float t){return add(scale(a,1.f-t),scale(b,t));}
M48 float luma(float3 a){return dp(a,rgb(.2126f,.7152f,.0722f));}
M48 float sq(float a){return a*a;}
M48 float pow5(float a){return a*sq(sq(a));}
M48 float fract1(float x){return x-floorf(x);}
M48 float ramp(float a,float b,float x){
    float t=sat((x-a)/(b-a)); return t*t*(3.f-2.f*t);
}
M48 float resolved(float footprint,float period){
    return 1.f-ramp(.18f,.7f,footprint/period);
}
// 32-bit avalanche over signed lattice coordinates. No lookup tiles or sine hashes.
M48 unsigned avalanche(unsigned x){
    x^=x>>16u; x*=0x7feb352du; x^=x>>15u; x*=0x846ca68bu; return x^(x>>16u);
}
M48 float dice(int i,int j,unsigned key){
    unsigned h=avalanche(unsigned(i)*0x9e3779b1u+unsigned(j)*0x85ebca77u+key);
    return float(h>>8u)*(1.f/16777216.f);
}
M48 float fade5(float x){return x*x*x*(x*(6.f*x-15.f)+10.f);}
M48 Field field(float x,float y,unsigned k){
    int i=int(floorf(x)),j=int(floorf(y));
    float a=dice(i,j,k),b=dice(i+1,j,k),c=dice(i,j+1,k),d=dice(i+1,j+1,k);
    float p=fract1(x),q=fract1(y),u=fade5(p),v=fade5(q);
    Field f;
    f.value=lerp1(lerp1(a,b,u),lerp1(c,d,u),v);
    f.dx=30.f*sq(p*(1.f-p))*lerp1(b-a,d-c,v);
    f.dy=30.f*sq(q*(1.f-q))*lerp1(c-a,d-b,u);
    return f;
}
M48 float noise2(float x,float y,unsigned k){return field(x,y,k).value;}
// Compact radial C3 kernels on a skew lattice. Gradient orientations are
// continuous (octahedral 2D encoding), so thresholding does not reveal
// square value-noise contours in flaked paint or mineral inclusions.
M48 float kernel(float x,float y,int i,int j,unsigned k){
    float weight=fmaxf(0.f,.5f-x*x-y*y);
    float t=dice(i,j,k)*4.f-2.f;
    float gy=fabsf(t)-1.f;
    float gx=(t<0.f?-1.f:1.f)*(1.f-fabsf(gy));
    return sq(sq(weight))*(gx*x+gy*y)/sqrtf(gx*gx+gy*gy);
}
M48 float grain(float x,float y,float freq,float footprint,unsigned k){
    float w=resolved(footprint,1.f/freq);
    if(w<=0.f)return 0.f;
    float u=x*freq*.63f,v=y*freq*.63f;
    float s=(u+v)*.3660254038f;
    int i=int(floorf(u+s)),j=int(floorf(v+s));
    float z=float(i+j)*.2113248654f;
    float a=u-float(i)+z,b=v-float(j)+z;
    int m=a>b?1:0,n=1-m;
    float sum=kernel(a,b,i,j,k)
        +kernel(a-float(m)+.2113248654f,b-float(n)+.2113248654f,i+m,j+n,k)
        +kernel(a-.5773502692f,b-.5773502692f,i+1,j+1,k);
    return w*36.f*sum;
}
// Stable axis choice on planar facades. N need not face toward +Z.
M48 Plane plane(float3 P,float3 N){
    Plane p;
    p.u=fabsf(N.x)>fabsf(N.z)?rgb(0,0,1):rgb(1,0,0);
    p.v=rgb(0,1,0);
    if(fabsf(N.y)>.707107f){p.u=rgb(1,0,0);p.v=rgb(0,0,1);}
    p.x=dp(p.u,P);p.y=dp(p.v,P);
    return p;
}
M48 float3 bump(float3 n,Plane p,float dx,float dy){
    float3 g=add(scale(p.u,dx),scale(p.v,dy));
    return unit(add(scale(n,1.f+dp(n,g)),scale(g,-1.f)));
}
M48 Surface plain(float3 n,float3 base){
    Surface s;
    s.normal=n;s.albedo=clamp3(base);s.f0=grey(.04f);
    s.roughness=.72f;s.ao=1.f;s.metallic=0.f;s.wet=0.f;s.height=0.f;
    return s;
}
M48 float3 fresnel(float3 f0,float cosine){
    return blend(f0,grey(1.f),pow5(1.f-sat(cosine)));
}
// Isotropic Trowbridge-Reitz with separable Smith visibility. Differential
// form 1-NoH^2 via cross product keeps even very narrow highlights finite.
M48 float3 brdf(Surface s,float3 V,float3 L){
    float nv=sat(dp(s.normal,V)),nl=sat(dp(s.normal,L));
    if(nv<=0.f||nl<=0.f)return grey(0.f);
    float3 h=unit(add(V,L));
    float nh=sat(dp(s.normal,h)),vh=sat(dp(V,h));
    float a2=sq(sq(fmaxf(.045f,s.roughness)));
    float3 q=add(h,scale(s.normal,-nh));
    float D=a2/(3.14159265f*sq(fmaxf(a2,dp(q,q)+a2*nh*nh)));
    float vis=1.f/((nv+sqrtf(a2+(1.f-a2)*nv*nv))*(nl+sqrtf(a2+(1.f-a2)*nl*nl)));
    float3 spec=scale(fresnel(s.f0,vh),D*vis);
    float trans=(1.f-pow5(1.f-nv))*(1.f-pow5(1.f-nl));
    float3 diff=mul(s.albedo,add(grey(1.f),scale(s.f0,-1.f)));
    return add(spec,scale(diff,.318309886f*trans*(1.f-s.metallic)));
}
// END shared
}
