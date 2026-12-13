#pragma once
#ifndef M48_HAVE_HIDE
#define M48_HAVE_HIDE 1
#endif
#include "common.cuh"
#include "scan_coefficients.cuh"
namespace mat1848 {
// BEGIN shared
// Compact-support analytic random fields. The lattice fundamental area is
// 1/sqrt(3). Integrating the squared radial kernel gives the variance
// pi*sqrt(3)/(2*1024*90). Its normalization is included in scanJet.
M48 Field scanCorner(float x,float y,int i,int j,unsigned key){
    float w=fmaxf(0.f,.5f-x*x-y*y);
    float t=dice(i,j,key)*4.f-2.f;
    float gy=fabsf(t)-1.f;
    float gx=(t<0.f?-1.f:1.f)*(1.f-fabsf(gy));
    float inv=1.f/sqrtf(gx*gx+gy*gy);
    float s=gx*x+gy*y;
    float d=w*w*w*inv;
    Field a;
    a.value=d*w*s;
    a.dx=d*(w*gx-8.f*x*s);a.dy=d*(w*gy-8.f*y*s);
    return a;
}
M48 Field scanJet(float x,float y,unsigned key){
    float skew=(x+y)*.3660254038f;
    int i=int(floorf(x+skew)),j=int(floorf(y+skew));
    float unskew=float(i+j)*.2113248654f;
    float u=x-float(i)+unskew,v=y-float(j)+unskew;
    int a=u>v?1:0,b=1-a;
    Field m=scanCorner(u,v,i,j,key);
    Field n=scanCorner(u-float(a)+.2113248654f,v-float(b)+.2113248654f,i+a,j+b,key);
    Field z=scanCorner(u-.5773502692f,v-.5773502692f,i+1,j+1,key);
    m.value=184.04795f*(m.value+n.value+z.value);
    m.dx=184.04795f*(m.dx+n.dx+z.dx);
    m.dy=184.04795f*(m.dy+n.dy+z.dy);
    return m;
}
M48 float harmonicSlope(float a,float b){
    return a*b<=0.f?0.f:2.f*a*b/(a+b);
}
// Inverse measured marginal in a Gaussian copula. A monotone cubic avoids
// discontinuities of the relief derivative. The first three Hermite terms
// integrate unresolved Gaussian variation as the signal leaves the pixel.
M48 Field scanMap(int id,float x,float power){
    float u=fminf(31.999998f,fmaxf(0.f,4.f*x+16.f));
    int j=int(floorf(u)),i=id*33+j;
    float t=fract1(u),a=scanQuantile[i],b=scanQuantile[i+1],d=b-a;
    float da=j>0?harmonicSlope(a-scanQuantile[i-1],d):d;
    float db=j<31?harmonicSlope(d,scanQuantile[i+2]-b):d;
    float c=3.f*d-2.f*da-db,e=da+db-2.f*d;
    float fitted=a+t*(da+t*(c+t*e));
    float slope=fabsf(x)>=4.f?0.f:4.f*(da+t*(2.f*c+3.f*e*t));
    float q1=scanMoments[3*id],q2=scanMoments[3*id+1],q3=scanMoments[3*id+2];
    float expected=x*q1+(x*x-power)*q2+(x*x-3.f*power)*x*q3;
    float deriv=q1+2.f*x*q2+3.f*(x*x-power)*q3;
    float blendW=sq(sq(sat(power)));
    Field r;
    r.value=lerp1(expected,fitted,blendW);
    r.dx=lerp1(deriv,slope,blendW);r.dy=0.f;
    return r;
}
struct Wear {
    float3 color;
    float h,dx,dy,rough,unresolved;
};
// 0 clay, 1 cobble, 2 oak (+x), 3 iron, 4 leather, 5 lime, 6 worn clay,
// 7 paving, 8 shutter (+y), 9 weathered log (+y), 10 rust, 11 plate,
// 12 linen, 13 wool, 14 rough stone, 15 mud, 16 tile, 17 willow,
// 18 plaster, 19 leaf litter. The caller supplies the actual pigment.
// x,y in metres. The fields are ordered by RMS spatial frequency, cycles/m.
M48 Wear scanWear(int kind,float x,float y,float fp,unsigned seed){
    if(kind<0||kind>=M48_SCAN_MODELS){
        Wear clean;
        clean.color=grey(1.f);clean.rough=.72f;clean.h=0.f;
        clean.dx=0.f;clean.dy=0.f;clean.unresolved=0.f;
        return clean;
    }
    fp=fmaxf(0.f,fp);
    float h=0.f,r=0.f,c0=0.f,c1=0.f,c2=0.f,dx=0.f,dy=0.f;
    float vh=0.f,vr=0.f,v0=0.f,v1=0.f,v2=0.f,vs=0.f;
    unsigned key=seed+unsigned(kind)*0x62b704edu;
    #if defined(__CUDA_ARCH__) || defined(__CUDACC_RTC__)
    #pragma unroll 1
    #endif
    for(int j=0;j<scanCount;++j){
        int i=(kind*scanCount+j)*10;
        float cycles=fp*scanBands[i+4];
        if(cycles>=2.08f)break;
        // Gaussian with the same variance as a square pixel.
        // C1 tail avoids a small jump at the early exit.
        float atten=expf(-1.644934067f*cycles*cycles)*(1.f-ramp(1.75f,2.08f,cycles));
        float a=scanBands[i],b=scanBands[i+1],c=scanBands[i+2],d=scanBands[i+3];
        unsigned id=avalanche(key+unsigned(j)*0x9e3779b9u);
        float u=float(id&65535u)/65536.f,v=float(id>>16u)/65536.f;
        Field s=scanJet(a*x+b*y+u,c*x+d*y+v,id);
        float ah=atten*scanBands[i+5],ar=atten*scanBands[i+6];
        float a0=atten*scanBands[i+7],a1=atten*scanBands[i+8],a2=atten*scanBands[i+9];
        h+=s.value*ah;r+=s.value*ar;c0+=s.value*a0;c1+=s.value*a1;c2+=s.value*a2;
        dx+=ah*(s.dx*a+s.dy*c);dy+=ah*(s.dx*b+s.dy*d);
        vh+=ah*ah;vr+=ar*ar;v0+=a0*a0;v1+=a1*a1;v2+=a2*a2;
        vs+=ah*ah*(a*a+b*b+c*c+d*d);
    }
    Field z=scanMap(5*kind,h,vh);
    float gain=scanInfo[4*kind+1];
    Wear w;
    w.h=gain*z.value;w.dx=gain*z.dx*dx;w.dy=gain*z.dx*dy;
    w.rough=scanInfo[4*kind]+scanMap(5*kind+1,r,vr).value;
    w.color=rgb(1.f+scanMap(5*kind+2,c0,v0).value,
                1.f+scanMap(5*kind+3,c1,v1).value,
                1.f+scanMap(5*kind+4,c2,v2).value);
    w.unresolved=scanInfo[4*kind+2]*sat(1.f-vs/scanInfo[4*kind+3]);
    return w;
}
// Unresolved slopes broaden the interface. A finite-band moment match to
// the GGX core is an approximation, not an assertion of finite GGX variance.
M48 float roughCore(float r,float variance){
    return sqrtf(sqrtf(sat(sq(sq(fmaxf(.045f,r)))+.5f*variance)));
}
M48 Surface substrate(Surface s,Plane p,Wear w,float fraction){
    s.albedo=clamp3(mul(s.albedo,blend(grey(1.f),w.color,fraction)));
    s.roughness=lerp1(s.roughness,roughCore(w.rough,w.unresolved),fraction);
    s.normal=bump(s.normal,p,fraction*w.dx,fraction*w.dy);
    s.height+=w.h*fraction;
    return s;
}
M48 Surface hide(Plane p,float3 N,float3 base,float fp,unsigned seed=0u){
    Surface s=plain(N,base);s.f0=grey(.043f);
    return substrate(s,p,scanWear(4,p.x,p.y,fp,seed),1.f);
}
// END shared
}
