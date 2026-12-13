#pragma once
namespace atm1848 {
__device__ __forceinline__ void inspectPixel(){
    uint3 q=optixGetLaunchIndex();
    int i=q.x+params.width*q.y;
    auto r=cine::lens(params.eye,params.aim,params.hfov,params.focus,0,params.roll,
        q.x,q.y,params.width,params.height,.5f,.5f,0,0,.5f,550,0);
    float3 o=r.origin,d=r.direction;
    unsigned hit=0,x=0,y=0,z=0,mat=0,id=0,u=0,b=0;
    optixTrace(params.world,o,d,.00018f,6000.f,0,255,OPTIX_RAY_FLAG_DISABLE_ANYHIT,0,1,0,hit,x,y,z,mat,id,u,b);
    float length=__uint_as_float(hit);
    if(d.y<0.f && o.y>0.f)length=fminf(length,-o.y/d.y);
    const Scene* s=(const Scene*)params.atmosphere;
    float3 tr,clear=v(1.f),scatter=v(0.f);
    float observed=0.f,delta=0.f;
    bool miss=length>=1.e5f;
    if(miss){
        float3 cloud=sky(s,o,d);
#ifdef ATM_HAS_BASIN
        float3 change=sub(cloud,cloudless(s,o,d));
#else
        float3 change=sub(cloud,clearSky(s,d));
#endif
        observed=cloud.y;
        delta=sqrtf(::atm1848::dot3(change,change));
    }else{
        scatter=air(s,o,d,length,v(0.f),&clear);
    }
    float3 haze=transport(s,o,d,length,.5f,tr);
    float loss=1.f-sat(tr.y/fmaxf(1.e-30f,clear.y));
    params.color[i]=make_float4(loss,miss?1.f:0.f,delta,1.f);
    params.normalDepth[i]=make_float4(1.f-clear.y,observed,scatter.y,length);
    params.albedoMoment[i]=make_float4(haze.x,haze.y,haze.z,0.f);
}
}
