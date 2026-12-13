// Optional visibility of shallow submerged objects. Include after river.cuh.
// All dot products are in the same right-handed world frame as the water.
#pragma once
namespace ohio {
#define OH_SUB __device__ __forceinline__
OH_SUB float3 refractBelow(float3 ray,float3 n){
    // Snell at the air–water boundary. The normal points towards the air.
    constexpr float eta=1.f/1.333f;
    float c=sat(-(ray.x*n.x+ray.y*n.y+ray.z*n.z));
    float k=eta*c-sqrtf(1.f-eta*eta*(1.f-c*c));
    return make_float3(eta*ray.x+k*n.x,eta*ray.y+k*n.y,eta*ray.z+k*n.z);
}
OH_SUB float underBand(float wa,float sa,float sb,float mu,float ml,float phase,
                       Strata s,float ground){
    // Keep the local texture on unscattered paths. Multiple scattering
    // returns a smooth water-leaving term instead of an in-focus texture.
    float path=1.f/ml+1.f/mu;
    Flux a=fluxes(wa+sa*s.clear,sb*s.clear,path*s.upper,mu,phase);
    Flux b=fluxes(wa+sa*s.rich,sb*s.rich,path*s.lower,mu,phase);
    float single=a.direct+a.beamT*b.direct;
    float multiple=a.multiple+a.diffuseT*b.multiple;
    return .54f*(single+multiple)+a.beamT*b.beamT*ground;
}
OH_SUB float3 submerged(float depth,float suspension,float distance,float3 transmitted,
                        float3 normal,float3 sun,float3 incident,float3 bottom){
    float3 beam=refractBelow(make_float3(-sun.x,-sun.y,-sun.z),normal);
    float mu=fmaxf(.15f,-transmitted.y),ml=fmaxf(.15f,-beam.y);
    // beam points into water, transmitted points away from the eye.
    // HG compares the incident beam with the return photon, -transmitted.
    float scatter=-(beam.x*transmitted.x+beam.y*transmitted.y+beam.z*transmitted.z);
    float phase=hg(fminf(1.f,fmaxf(-1.f,scatter)),.87f);
    float height=distance*mu;
    Strata s=column(fmaxf(height,depth),suspension);
    s.lower=fmaxf(0.f,height-s.upper);
    s.upper=fminf(height,s.upper);
    return make_float3(incident.x*underBand(.43f,.19f,5.75f,mu,ml,phase,s,bottom.x),
                       incident.y*underBand(.12f,.44f,5.27f,mu,ml,phase,s,bottom.y),
                       incident.z*underBand(.19f,1.18f,4.72f,mu,ml,phase,s,bottom.z));
}
OH_SUB bool nearObject(const float4* grid,float3 p,float h,float pixel){
    if(pixel>.058f)return false;
    if(h<1.06f)return true;
    if(fabsf(p.x-40.f)<4.5f&&fabsf(p.z-20.f)<2.65f)return true;
    const float4* a=grid+AREA;
    if(a[4].w==1850.f&&fabsf(p.x-a[64].w)<9.f&&fabsf(p.z-a[65].w)<5.25f)return true;
    return hullBand(grid,p.x,p.z).x<1.04f;
}
#undef OH_SUB
}
