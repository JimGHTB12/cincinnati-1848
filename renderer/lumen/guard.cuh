#pragma once
// Opt-in substitutions for R1 resolveIndirect. No Guide/Scene ABI change.
namespace sensor34 {
__device__ inline V modulation(V a) {
    // A black channel supplies no irradiance estimate. Limit the inverse
    // gain there without biasing every dark but measurable pigment.
    return {fmaxf(.012f,a.x),fmaxf(.012f,a.y),fmaxf(.012f,a.z)};
}
__device__ inline float ramp(float x) {
    x=fminf(1.f,fmaxf(0.f,x));return x*x*(3.f-2.f*x);
}
__device__ inline float confidence(V a,V b,float depthError){
    // Keep angular discrimination independent of within-pixel normal variance.
    float aa=dot(a,a),bb=dot(b,b),ab=dot(a,b);
    if(aa<=.92f||bb<=.92f||ab<=0.f||depthError>=4.f)return 0;
    // Smooth confidence avoids a hard switch as grazing geometry moves.
    float cosine=ab/sqrtf(aa*bb);
    return ramp((fminf(aa,bb)-.92f)/.06f)*ramp((4.f-depthError)*.5f)
         * ramp((cosine-.99026807f)/(.99939083f-.99026807f)); // 8 to 2 degrees
}
}
