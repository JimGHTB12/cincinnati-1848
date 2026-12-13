#pragma once
#if defined(__CUDACC__) || defined(__CUDACC_RTC__)
#define MD25_FN __host__ __device__ __forceinline__
#else
#include <cmath>
#define MD25_FN inline
#endif

// All lengths in metres. Directions normalized in an orthonormal rest
// frame (toward eye, toward light, positive z outward). The macro hit
// lies at z=0. Displacement is signed, so a ridge reduces ray distance.
namespace md25 {
struct Dir {float x,y,z;};
struct Query {
    float u,v,fp;
    Dir eye,light;
    float low,high;       // enclosing height interval, low <= 0 <= high
    float edge=1.e6f;     // nearest real boundary, never a triangle diagonal
    float grade=1.e6f;    // optional dry-ground contact distance
    float cutoff=.002f;   // end of relief LOD transition
};
struct Hit {
    float u,v,height,dt,sx,sy,visibility,cavity,weight;
};
MD25_FN float clamp01(float x){return fminf(1.f,fmaxf(0.f,x));}
MD25_FN float smooth(float x){x=clamp01(x);return x*x*(3.f-2.f*x);}
MD25_FN float sqr(float x){return x*x;}
// Normal drop for a quarter circle, with a continuous join to the face.
// Supply distance to a physical edge in the *sampled* tangent chart.
MD25_FN float bevel(float distance,float radius){
    float d=clamp01(distance/fmaxf(radius,1.e-9f));
    return radius*(sqrtf(d*(2.f-d))-1.f);
}
MD25_FN float contact(float grade,float cavity,float capillary){
    return smooth(1.f-fmaxf(grade,0.f)/fmaxf(1.e-6f,capillary*(1.f+.45f*cavity)));
}
MD25_FN float soaked(float dry,float wet){
    float trap=.46f*clamp01(wet);
    return dry*(1.f-trap)/(1.f-trap*clamp01(dry));
}
MD25_FN float weight(const Query& q){
    float extent=fmaxf(q.high,-q.low);
    if(q.fp>=q.cutoff||q.eye.z<=.025f||extent<=0.f||q.edge<=0.f)return 0.f;
    // Fade the entire height interval before the ray can leave the chart.
    float lateral=extent*sqrtf(fmaxf(0.f,1.f-sqr(q.eye.z)))/q.eye.z;
    float edge=smooth(q.edge/fmaxf(1.e-7f,1.5f*lateral+2.f*q.fp));
    return edge*smooth((q.eye.z-.025f)/.075f)*smooth((q.cutoff-q.fp)/(.65f*q.cutoff));
}
struct Quality {
    int steps=16,refine=5,shadow=10;
    float epsilon=.00004f;
};
// F(u,v) returns signed unattenuated height, prefiltered at footprint.
// The first sampled sign change is refined, never a later crossing.
template<class F> MD25_FN Hit trace(const Query& q,const F& field,Quality quality={}){
    Hit r={q.u,q.v,0,0,0,0,1,0,weight(q)};
    if(r.weight==0.f)return r;
    const float ax=q.eye.x/q.eye.z,ay=q.eye.y/q.eye.z;
    const float top=q.high*r.weight,bottom=q.low*r.weight;
    float z=0.f;
    if(ax==0.f&&ay==0.f)z=r.weight*field(q.u,q.v);
    else {
        const int n=quality.steps>0?quality.steps:1;
        float above=top,below=bottom;
        for(int i=1;i<=n;i++){
            float h=top+(bottom-top)*(float(i)/n);
            if(h<=r.weight*field(q.u+ax*h,q.v+ay*h)){below=h;break;}
            above=h;
        }
        for(int i=0;i<quality.refine;i++){
            float h=.5f*(above+below);
            if(h>r.weight*field(q.u+ax*h,q.v+ay*h))above=h;
            else below=h;
        }
        z=.5f*(above+below);
    }
    r.u=q.u+ax*z;r.v=q.v+ay*z;r.dt=-z/q.eye.z;
    float e=fmaxf(quality.epsilon,.45f*q.fp);
    float center=field(r.u,r.v);
    r.height=r.weight*center;
    float a=field(r.u+e,r.v),b=field(r.u-e,r.v);
    float c=field(r.u,r.v+e),d=field(r.u,r.v-e);
    r.sx=(a-b)*(.5f*r.weight/e);r.sy=(c-d)*(.5f*r.weight/e);
    r.cavity=clamp01((a+b+c+d-4.f*center)*(.65f*r.weight/e));
    if(q.light.z<=0.f||quality.shadow<=0)return r;
    float side=sqrtf(sqr(q.light.x)+sqr(q.light.y));
    if(side<1.e-6f)return r;
    float bias=fmaxf(.08f*e,.000001f);
    float end=fminf((top-r.height)/q.light.z,
                    fminf(.055f,fmaxf(0.f,q.edge-fabsf(z)*sqrtf(ax*ax+ay*ay))/side));
    // More samples near the origin, cap at the first ceiling exit.
    for(int i=1;i<=quality.shadow;i++){
        float t=float(i)/quality.shadow;
        float s=end*t*(.24f+.76f*t);
        if(s<=bias)continue;
        float blocker=r.weight*field(r.u+s*q.light.x,r.v+s*q.light.y);
        float penumbra=.00465f*s+.12f*e;
        float clear=r.height+s*q.light.z+bias-blocker;
        r.visibility=fminf(r.visibility,smooth(.5f+.5f*clear/penumbra));
        if(r.visibility==0.f)break;
    }
    return r;
}
}
