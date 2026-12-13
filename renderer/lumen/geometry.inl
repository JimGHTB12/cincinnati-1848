#pragma once
RT_DEVICE U placementSlot23(U id){
    return id<placementBase23?id:sc.placementSlots[sc.placementTemplates[id-placementBase23]];
}
RT_DEVICE U variation23(U id){
    if(id<placementBase23)return 0;
    const float3 o=optixTransformPointFromObjectToWorldSpace(make_float3(0,0,0));
    // Hash the whole placement, never the changing optical hit or shading position.
    U h=hash32(id^0x3b0d96cbu);
    h=hash32(h^__float_as_uint(o.x));h=hash32(h^__float_as_uint(o.y));h=hash32(h^__float_as_uint(o.z));
    return h?h:1u;
}
RT_DEVICE V point23(float4 a){return {a.x,a.y,a.z};}
template<bool moving23> RT_DEVICE void shadeFibre23(){
    const FibreData23& layer=sc.fibres23[optixGetInstanceId()];
    U i=optixGetPrimitiveIndex(),index=layer.starts[i];
    const float4 *v=layer.points+index;
    float4 controls[4];
    if constexpr(moving23){
        // Current-hit overload in closest hit. Get hardware-interpolated
        // control positions and physical widths at this exact ray time.
        optixGetCubicBSplineVertexData(controls);
        v=controls;
    }
    const float *arc=layer.axial+index;
    const float u=optixGetCurveParameter(),s=1.f-u;
    const bool cubic=optixGetPrimitiveType()==OPTIX_PRIMITIVE_TYPE_ROUND_CUBIC_BSPLINE;
    V origin=point23(v[0]),b=point23(v[1])-origin;
    V tangent=b,center=b*u,second=V(0);
    float r=s*v[0].w+u*v[1].w,dr=v[1].w-v[0].w,axial=s*arc[0]+u*arc[1];
    if(cubic){
        // Uniform cubic B-spline and its first two derivatives, evaluated relative
        // to the first control to avoid cancellation at large world coordinates.
        V c=point23(v[2])-origin,d=point23(v[3])-origin;
        float w0=s*s*s/6,w1=(3*u*u*u-6*u*u+4)/6,w2=(3*s*s*s-6*s*s+4)/6,w3=u*u*u/6;
        float a0=-.5f*s*s,a1=1.5f*u*u-2*u,a2=2*s-1.5f*s*s,a3=.5f*u*u;
        center=b*w1+c*w2+d*w3;
        tangent=b*a1+c*a2+d*a3;
        second=b*(3*u-2)+c*(1-3*u)+d*u;
        r=w0*v[0].w+w1*v[1].w+w2*v[2].w+w3*v[3].w;
        dr=a0*v[0].w+a1*v[1].w+a2*v[2].w+a3*v[3].w;
        axial=w0*arc[0]+w1*arc[1]+w2*arc[2]+w3*arc[3];
        if(dot(tangent,tangent)<1.e-24f)tangent=d;
    }
    V dir=optixTransformVectorFromWorldToObjectSpace(optixGetWorldRayDirection());
    V q=(V(optixTransformPointFromWorldToObjectSpace(optixGetWorldRayOrigin()))-origin)+dir*optixGetRayTmax()-center;
    float speed2=fmaxf(1.e-24f,dot(tangent,tangent));
    if(cubic){
        q=q-tangent*(dot(q,tangent)/speed2);
        q=unit(q)*r;
        // Varying-width swept disc. Round-linear endcaps retain their sphere normal.
        float a=speed2-dot(q,second);
        if(fabsf(a)>speed2*1.e-5f)q=q-tangent*(r*dr/a);
    }
    if(dot(q,q)<1.e-24f)q=-dir;
    if(dot(tangent,tangent)<1.e-24f)tangent=X;
    V n=unit(optixTransformNormalFromObjectToWorldSpace(q));
    V t=unit(optixTransformVectorFromObjectToWorldSpace(tangent));
    uchar4 m=layer.pigment[i];
    optixSetPayload_0(__float_as_uint(optixGetRayTmax()));
    optixSetPayload_1((U(m.w)<<24)|(U(m.x)<<16)|(U(m.y)<<8)|m.z);
    optixSetPayload_2(__float_as_uint(n.x));optixSetPayload_3(__float_as_uint(n.y));optixSetPayload_4(__float_as_uint(n.z));
    optixSetPayload_5(__float_as_uint(axial));optixSetPayload_6(__float_as_uint(r));
    optixSetPayload_7(encodeUnit(t)|0x80000000u);
    optixSetPayload_8(encodeUnit(n));optixSetPayload_9(0);
}
extern "C" __global__ void __closesthit__fibre23(){shadeFibre23<false>();}
extern "C" __global__ void __closesthit__movingFibre23(){shadeFibre23<true>();}
