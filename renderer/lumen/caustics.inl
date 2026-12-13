#pragma once
// Director internal coordinates: Z up, world east = X, world south = -Y.
// Include after angularDensity and unfilteredEnergy in marsh.inl.
// This is the L_sun -> specular water -> diffuse receiver estimator only.
// crestPath must omit its first solar glint on indirect water connections.
// No visibility is inferred from the direction used to guide a sample.
#ifndef OHIO_CAUSTIC_SAMPLES
#define OHIO_CAUSTIC_SAMPLES 2
#endif
static_assert(OHIO_CAUSTIC_SAMPLES >= 1 && OHIO_CAUSTIC_SAMPLES <= 8);

namespace caustic32 {
struct Proposal {
    V axis,local;
    // The long-wave guide follows the river. A fixed component covers
    // decorrelated capillaries and a broad component covers wake slopes.
    RT_DEVICE V draw(float u,float v) const {
        V centre=axis;
        float k;
        if(u<.375f){ centre=local; k=1050.f; u/=.375f; }
        else if(u<.9375f){ k=470.f; u=(u-.375f)/.5625f; }
        else { k=80.f; u=(u-.9375f)*16.f; }
        float c=1+logf(fmaxf(1.e-8f,u))/k;
        return centre*c+around(centre,cosf(tau*v),sinf(tau*v))*sqrtf(fmaxf(0,1-c*c));
    }
    RT_DEVICE float pdf(V d) const {
        float c=dot(axis,d);
        return .375f*angularDensity(dot(local,d),1050.f)
             + .5625f*angularDensity(c,470.f)+.0625f*angularDensity(c,80.f);
    }
};
RT_DEVICE bool inside(V q){
    if(q.x< -768.f || q.x>2559.f)return false;
    float4 bank=ohio::bank(sc.river,q.x);
    return -q.y>=bank.x && -q.y<=bank.y;
}
__device__ __noinline__ V estimate(V o,V n,V ng,float fp,Proposal guide,float a,float b){
    V d=guide.draw(a,b);
    float nl=dot(n,d);
    if(nl<=0 || dot(ng,d)<=0 || d.z>=-.015f)return 0;
    float t=-o.z/d.z;
    V q=o+d*t;
    if(!inside(q))return 0;
    // Newton intersection with a terminal slope evaluation at the solved
    // position. Height and slope use the same time and spatial bandwidth.
    float4 w;
    #pragma unroll 1
    for(int j=0;j<4;j++){
        w=ohio::surface(sc.river,q.x,-q.y,sc.time,fp);
        float gap=w.x-q.z;
        if(fabsf(gap)<.00006f)break;
        float den=d.z-d.x*w.y+d.y*w.z;
        if(j==3 || den>=-.01f)return 0;
        t+=gap/den;
        q=o+d*t;
        if(t<=.0007f || !inside(q))return 0;
    }
    if(t<=.0007f)return 0;
    auto local=sc.wind_fetch?fetch48::resolve(q,fp,w):
                            fetch48::Surface{internal(ohio::normal(w)),0,w.w};
    V m=local.n;
    float mu=-dot(m,d);
    if(mu<=0 || dot(sc.sun,m)<=0)return 0;
    // unfilteredEnergy integrates to pi over solid angle, including
    // unresolved slope variance. No inverse-distance loss for radiance.
    float energy=sc.wind_fetch?fetch48::solar(m,d,sc.sun,local.cov):unfilteredEnergy(q,fp,mu,dot(sc.sun,reflect(d,m)));
    float weight=(1.f-sat(local.foam))*ohio::fresnel(mu)*nl*energy/(pi*guide.pdf(d));
    if(!(weight>0) || blocked(o,d,t-.00038f) ||
       blocked(q+m*.00038f,sc.sun,750.f))return 0;
    return sunPower(q)*weight;
}
}
RT_DEVICE V glancing(V p,V n,V ng,float fp,float eps,float a,float b){
    if(!sc.river || p.z<.002f || p.y>p.z*1.6f+4.f || p.y< -640.f)return 0;
    V axis=V(sc.sun.x,sc.sun.y,-sc.sun.z);
    if(dot(ng,axis)<-.36f)return 0;
    V o=p+ng*eps;
    V base=o-axis*(o.z/axis.z);
    V local=axis;
    if(caustic32::inside(base)){
        float4 field=ohio::field(sc.river,base.x,-base.y,ohio::bank(sc.river,base.x));
        local=reflect(sc.sun,internal(ohio::normal(field)));
    }
    caustic32::Proposal guide={axis,local};
    int count=p.z<3.f && fp<.042f ? OHIO_CAUSTIC_SAMPLES : 1;
    V sum=0;
    #pragma unroll 1
    for(int i=0;i<count;i++){
        // Cranley-Patterson shifts retain a uniform marginal for each draw.
        float u=a+float(i)/count,v=b+i*.618033989f;
        sum+=caustic32::estimate(o,n,ng,fp,guide,u-floorf(u),v-floorf(v));
    }
    return sum/float(count);
}
