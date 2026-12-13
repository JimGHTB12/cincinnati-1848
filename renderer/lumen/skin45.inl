#pragma once
// Lumen internal metres, both directions point OUT of the material.
// The closed hand has a 16+metres chart. Keratin, cornea and cut sleeves
// never start a walk. A separate random stream leaves path guides unchanged.
namespace dermis45 {
RT_DEVICE bool skin(float u){return fabsf(u-16.f)<.46f;}
RT_DEVICE float transmit(float cosine){return 1.f-pow5(1.f-sat(cosine));}
RT_DEVICE V wide(V diff,float nv,float nl){
 return diff*(transmit(nv)*transmit(nl));
}
RT_DEVICE void detail(mat1848::Surface& s,mat1848::Plane q,float fp){
 // #31 sculpts the actual joint folds. Irregular secondary clefts taper
 // through the pads in bind space, with relief vanishing below resolution.
 // Keep #28's existing pore gradients. Do not repeat that normal field.
 s.metallic=0;
 s.roughness=fmaxf(.415f,s.roughness);
 float cover=1.f-S(.00012f,.00063f,fp);
 if(cover<=0)return;
 float x=q.x-16.f,y=q.y;
 auto crev=mat1848::field(295.f*x+106.f*y,882.f*y-112.f*x,459u);
 float valley=(crev.value-.36f)*5.f;
 float a=.073f*cover*valley*expf(-valley*valley);
 s.normal=mat1848::bump(s.normal,q,a*(.334f*crev.dx-.127f*crev.dy),
                                  a*(.12f*crev.dx+crev.dy));
}
struct Boundary {float distance;V smooth,face;bool hand;};
struct Exit {V delta,normal,face,share;int flights;};
RT_DEVICE float sample(U& key){
 // 23 bits, open interval including under --use_fast_math.
 return ((hash32(key+=0x9e3779b9u)>>9)+.5f)*0x1p-23f;
}
RT_DEVICE V phase(V axis,float g,float u,float v){
 // Henyey-Greenstein inverse CDF, in the incoming flight frame.
 float q=(1.f-g*g)/(1.f-g+2.f*g*u);
 float z=fmaxf(-1.f,fminf(1.f,(1.f+g*g-q*q)/ (2.f*g)));
 return axis*z+around(axis,cosf(tau*v),sinf(tau*v))*sqrtf(fmaxf(0,1-z*z));
}
template<class Trace>
RT_DEVICE Exit walk(Trace query,V p,V face,V d,U key){
 // Reduced-scattering effective dermis. Exponential flights and continuous
 // Beer absorption over travelled length, including the partial last flight.
 // Track delta locally to avoid accumulating roundoff at the 510 m origin.
 constexpr float invEta=1.f/1.40f;
 float mu=sat(-dot(face,d));
 V dir=d*invEta+face*(invEta*mu-sqrtf(1.f-sq(invEta)*(1.f-mu*mu)));
 V x=-face*.000049f;
 float path=0;
 key^=0xc369a45du;
 #pragma unroll 1
 for(int j=0;j<12;j++){
    float step=-logf(sample(key))*.00054f;
    Boundary hit=query(p+x,dir,step);
    if(hit.distance<step){
       if(!hit.hand)break;
       V ng=dot(dir,hit.face)>0?hit.face:-hit.face;
       V n=dot(ng,hit.smooth)>0?hit.smooth:-hit.smooth;
       path+=hit.distance;
       // Skin dye already encodes hemispherical reflectance. Redistribution
       // replaces a fraction of that budget. Absorbed and long-path tails
       // stay in the local closure, never a second diffuse light source.
       V share(expf(-84.f*path),expf(-366.f*path),expf(-565.f*path));
       return {x+dir*hit.distance,n,ng,share,j+1};
    }
    x+=dir*step; path+=step;
    float a=sample(key),b=sample(key);
    dir=phase(dir,.32f,a,b);
 }
 return {V(0),face,face,V(0),0};
}
#ifdef __CUDACC__
struct RayQuery {
 RT_DEVICE Boundary operator()(V o,V d,float stop) const {
    // The production trace tmin is 180 microns. It would skip a large
    // fraction of the last free flights. Preserve ray time and 10 payloads.
    if(stop<=.000002f)return {stop,V(0),V(0),false};
    U a=1,b=0,c=0,e=0,f=0,u=0,v=0,axis=0,face=0,variation=0;
    optixTrace(sc.world,o,d,.000002f,stop,shutterTime(),255,0,0,1,0,
               a,b,c,e,f,u,v,axis,face,variation);
    if(!a)return {stop,V(0),V(0),false};
    return {__uint_as_float(a),V(__uint_as_float(c),__uint_as_float(e),__uint_as_float(f)),
            decodeUnit(face),((b>>24)&127u)==SKIN && skin(__uint_as_float(u))};
 }
};
static __device__ __noinline__ V redistribute(V p,V face,V d,V sun,V diff,float nv,
                                             float nl,V tr,float fp,float eps,U key){
 float w=.64f*(1-S(.00083f,.0024f,fp));
 if(w<=0)return 0;
 Exit e=walk(RayQuery{},p,face,d,key);
 if(!e.flights)return 0;
 float xl=sat(dot(e.normal,sun));
 V other=0;
 if(xl>0&&dot(e.face,sun)>0)
    other=visibility(p+e.delta+e.face*eps,sun,2200.f,fp)*(xl*transmit(xl));
 V local=tr*(sat(nl)*transmit(nl));
 return diff*e.share*(other-local)*(w*transmit(nv));
}
#endif
}
