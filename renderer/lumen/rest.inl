// Clip-space or moving world noise would slide across harness as the team
// flexed. Derive the tangent from actual split rest vertices on this triangle.
RT_DEVICE U encodeUnit(V n){
 n=n/(fabsf(n.x)+fabsf(n.y)+fabsf(n.z));
 float x=n.z>=0?n.x:copysignf(1-fabsf(n.y),n.x);
 float y=n.z>=0?n.y:copysignf(1-fabsf(n.x),n.y);
 return U((x+1)*16383.f+.5f)|(U((y+1)*16383.f+.5f)<<15);
}
RT_DEVICE V decodeUnit(U b){
 V n=V(float(b&32767)/16383.f-1,float((b>>15)&32767)/16383.f-1,0);
 n.z=1-fabsf(n.x)-fabsf(n.y);
 float v=fmaxf(-n.z,0.f);
 n.x-=copysignf(v,n.x);n.y-=copysignf(v,n.y);
 return unit(n);
}
RT_DEVICE void sampleRest(const Tri &f){
 U axis=0;float u=0,v=0;
 if(f.kind==6){
    float2 xy=optixGetTriangleBarycentrics();
    float2 a=f.uv[0],b=f.uv[1],c=f.uv[2];
    u=a.x+(b.x-a.x)*xy.x+(c.x-a.x)*xy.y;
    v=a.y+(b.y-a.y)*xy.x+(c.y-a.y)*xy.y;
 }else if(f.kind==14||f.kind==24||f.kind==23||f.kind==21||f.kind==22||f.kind==10||f.kind==15||
     (f.kind==12&&f.uv[0].x>19.5f&&f.uv[0].x<20.5f&&f.uv[1].x>19.5f&&f.uv[1].x<20.5f&&f.uv[2].x>19.5f&&f.uv[2].x<20.5f)||
     (f.kind==25&&f.uv[0].x>=32.f&&f.uv[0].x<56.f&&f.uv[1].x>=32.f&&f.uv[1].x<56.f&&f.uv[2].x>=32.f&&f.uv[2].x<56.f)){
    float2 a=f.uv[0],b=f.uv[1],c=f.uv[2];
    V m((b.x-a.x),(c.x-a.x),0),n((b.y-a.y),(c.y-a.y),0);
    float det=m.x*n.y-m.y*n.x;
    if(fabsf(det)>1.e-13f){
       float2 xy=optixGetTriangleBarycentrics();
       u=a.x+m.x*xy.x+m.y*xy.y;v=a.y+n.x*xy.x+n.y*xy.y;
       V t=(f.b-f.a)*n.y-(f.c-f.a)*n.x;
       t=optixTransformVectorFromObjectToWorldSpace(t*copysignf(1.f,det));
       axis=encodeUnit(t) | (det<0?1u<<30:0);
    }
 }
 optixSetPayload_5(__float_as_uint(u));optixSetPayload_6(__float_as_uint(v));optixSetPayload_7(axis);
}
