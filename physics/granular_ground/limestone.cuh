#pragma once
// R1 __closesthit__hit calls this after sampleRest. The host uses
// optixGetInstanceId() as the shared Tri slot. It may change between frames,
// so never seed patterns from its numeric value. Only tagged limestone uses
// the two otherwise idle rest payloads. No texture or new SBT entry.
namespace gg35 {
static __forceinline__ __device__ unsigned avalanche(unsigned x){
    x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^(x>>16);
}
static __forceinline__ __device__ float smooth(float x){
    x=fminf(1.f,fmaxf(0.f,x));return x*x*(3.f-2.f*x);
}
static __forceinline__ __device__ unsigned byte(float x){
    return unsigned(fminf(248.f,fmaxf(3.f,x+.5f)));
}
static __forceinline__ __device__ void limestone(Tri& t){
    if(t.kind!=8u||t.uv[0].x!=-35.f)return;
    const float3 o=optixTransformPointFromObjectToWorldSpace(make_float3(0.f,0.f,0.f));
    const unsigned h=avalanche(__float_as_uint(o.x)^avalanche(__float_as_uint(o.y))^
                               avalanche(__float_as_uint(o.z)));
    const float2 b=optixGetTriangleBarycentrics();
    const float local=t.a.y*(1.f-b.x-b.y)+t.b.y*b.x+t.c.y*b.y;
    const float wear=smooth((local-.53f)*2.7f)*t.uv[0].y;
    const float collar=smooth((.58f-local)*2.4f);
    // o is in renderer axes: internal Z is physical height.
    float damp=smooth((.77f-o.z)*1.72f)*.51f+.35f*collar;
    damp*=.63f+.37f*float(h&255u)/255.f;
    const float value=1.f+.19f*(float((h>>8)&255u)/255.f-.5f)-.18f*damp+.033f*wear;
    const float tint=(float((h>>16)&255u)/255.f-.5f)*12.f;
    t.color=(byte(float(t.color>>16)*value+tint)<<16)|
            (byte(float((t.color>>8)&255u)*value)<<8)|
             byte(float(t.color&255u)*value-tint*.83f);
    optixSetPayload_5(__float_as_uint(wear));
    optixSetPayload_6(__float_as_uint(damp));
}
static __forceinline__ __device__ float polish(float rough,float wear,float damp){
    // Modify dry roughness before the director's single water-film pass.
    return rough*(1.f-.19f*wear-.11f*damp);
}
}
