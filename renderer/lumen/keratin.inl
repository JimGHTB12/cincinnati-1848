#pragma once
// Single-fibre scattering in cylindrical coordinates. The signed impact
// comes from the real round OptiX intersection. No averaged ribbon normal.
// The lobe decomposition follows Marschner, d'Eon, and Chiang et al. (2016).
// Work in ds dphi, s = dot(direction, root-to-tip), so the density already
// includes the angular measure used by the path integrator.
namespace keratin {
struct Cylinder {
    V axis,front,side,radial;
    float elevation,gamma,refract,tilt,variance,scale;
    V R,TT,TRT,rest;
};
struct Exit {
    V towardLight,continuation,flux;
};
RT_DEVICE float clip(float x){return fminf(1.f,fmaxf(-1.f,x));}
RT_DEVICE float cosine(float s){return sqrtf(sat((1-s)*(1+s)));}
RT_DEVICE float wrap(float a){return a-tau*floorf(a/tau+.5f);}
RT_DEVICE float attenuation(float tint,float diameter,float sigma){
    float logA=logf(fminf(1.f,fmaxf(tint,.0001f)));
    return expf(-diameter*sq(logA/sigma));
}
RT_DEVICE Cylinder prepare(V direction,V radial,V wo,V tint,U type){
    Cylinder c;
    c.axis=unit(direction);
    float s=clip(dot(c.axis,wo));
    c.front=wo-c.axis*s;
    if(dot(c.front,c.front)<1.e-10f)c.front=cross(c.axis,fabsf(c.axis.z)<.9f?Z:X);
    c.front=unit(c.front);
    c.side=unit(cross(c.axis,c.front));
    c.radial=unit(radial-c.axis*dot(radial,c.axis));
    c.elevation=asinf(s);
    float offset=fminf(.999999f,fmaxf(-.999999f,dot(c.side,c.radial)));
    float eta=1.55f;
    float cs=cosine(s),ct=sqrtf(eta*eta-s*s);
    float inward=offset*cs/ct;
    c.gamma=asinf(offset);
    c.refract=asinf(inward);
    // Roughness and cuticle inclination are assumptions for untreated
    // scalp, lashes, beard and equine fibres respectively, in radians.
    c.tilt=type==42?.0384f:type==43?.0436f:type==44?.0506f:.0349f;
    float rms=type==42?.122f:type==43?.149f:type==44?.171f:.136f;
    c.variance=rms*rms;
    float a=type==42?.243f:type==43?.287f:type==44?.335f:.268f;
    c.scale=.265f*a+1.194f*sq(a);
    // Shaders receive linearized bulk reflectance. Use the inverse
    // multiple-transport fit for absorption per fibre radius. Travel is
    // the refracted chord measured in the same units. Resolution and
    // the number of control vertices do not enter the absorption.
    float sigma=5.969f+a*(-.215f+a*(2.532f+a*(-10.73f+a*(5.574f+.245f*a))));
    float chord=2.f*eta*cosine(inward)/ct;
    V T(attenuation(tint.x,chord,sigma),attenuation(tint.y,chord,sigma),
        attenuation(tint.z,chord,sigma));
    float F=filament::fresnel(cs*cosine(offset),eta);
    c.R=F;
    c.TT=T*sq(1-F);
    V k=T*F;
    c.TRT=c.TT*k;
    c.rest=c.TRT*V(k.x/fmaxf(1.e-14f,1-k.x),k.y/fmaxf(1.e-14f,1-k.y),k.z/fmaxf(1.e-14f,1-k.z));
    return c;
}
// exp(-x) I_0(x). The small x recurrence integrates exp(x cos(phi))
// about the axis. Its large-x asymptotic expansion avoids overflow.
RT_DEVICE float scaledBessel(float x){
    if(x>=12.f){
        float u=1.f/(8.f*x);
        return sqrtf(1.f/(tau*x))*(1.f+u*(1.f+u*(4.5f+u*(37.5f+u*(459.375f+u*7441.875f)))));
    }
    float u=.25f*x*x,p=1.f;
    #pragma unroll
    for(int j=22;j>=1;j--)p=1.f+p*(u/(j*j));
    return expf(-x)*p;
}
RT_DEVICE float longitude(float s,float ct,float target,float variance){
    float st=sinf(target),cp=fabsf(cosf(target));
    // Marginal of a spherical exponential centred on the tilted cone.
    // The exponent is the squared chord, stable even at glancing incidence.
    float k=1.f/variance;
    float out=scaledBessel(k*ct*cp)*expf(-.5f*k*(sq(s-st)+sq(ct-cp)));
    return k*out/(1.f-expf(-2.f*k));
}
RT_DEVICE float azimuth(float a,float width){
    float u=expf(-fabsf(wrap(a))/width);
    float tail=expf(-pi/width);
    return (1.f+tail)*u/(width*(1.f-tail)*sq(1.f+u));
}
RT_DEVICE float inverseAzimuth(float u,float width){
    float a=expf(-pi/width);
    float x=fmaxf(0x1p-25f,fminf(1.f-0x1p-24f,u));
    return width*logf((x+a*(1-x))/(1-x+a*x));
}
RT_DEVICE float aim(const Cylinder& c,int k){
    return (k==0?-2.f:k==1?1.f:k==2?4.f:0.f)*c.tilt-c.elevation;
}
RT_DEVICE float spread(const Cylinder& c,int k){
    return c.variance*(k==0?1.f:k==1?.25f:4.f);
}
RT_DEVICE float phase(const Cylinder& c,int k){
    // Side is axis x view. Reflection is rotated by twice the signed
    // incidence offset. Each subsequent chord turns by pi-2 gamma_t.
    return 2.f*c.gamma+k*(pi-2.f*c.refract);
}
RT_DEVICE V evaluate(const Cylinder& c,V wi){
    float s=clip(dot(wi,c.axis)),cs=cosine(s);
    float angle=atan2f(dot(wi,c.side),dot(wi,c.front));
    V out=0;
    #pragma unroll
    for(int j=0;j<4;j++){
        float M=longitude(s,cs,aim(c,j),spread(c,j));
        float N=j==3?1.f/tau:azimuth(angle-phase(c,j),c.scale);
        out+=(j==0?c.R:j==1?c.TT:j==2?c.TRT:c.rest)*(M*N);
    }
    // sunPower is irradiance divided by pi throughout the integrator.
    return out*pi;
}
RT_DEVICE V sample(const Cylinder& c,float choose,float u,float v,V& throughput){
    // The remaining fraction inside the chosen energy interval is uniform
    // and supplies an independent azimuth for the spherical tilt draw.
    float a=max3(c.R),b=max3(c.TT),d=max3(c.TRT),e=max3(c.rest);
    float total=(a+b)+(d+e);
    float r=fminf(choose,1-0x1p-23f)*total;
    int p=0;
    if(r>=a){r-=a;p=1;if(r>=b){r-=b;p=2;if(r>=d&&e>0){r-=d;p=3;}}}
    V A=p==0?c.R:p==1?c.TT:p==2?c.TRT:c.rest;
    float prob=fmaxf(max3(A),1.e-30f);
    throughput=A*(total/prob);
    float beta=tau*sat(r/prob);
    float variance=spread(c,p);
    float cz=1.f+variance*logf(fmaxf(0x1p-32f,u+(1-u)*expf(-2.f/variance)));
    float target=aim(c,p);
    float s=clip(sinf(target)*cz+cosine(cz)*fabsf(cosf(target))*cosf(beta));
    float phi=p==3?tau*v:phase(c,p)+inverseAzimuth(v,c.scale);
    return c.axis*s+(c.front*cosf(phi)+c.side*sinf(phi))*cosine(s);
}
RT_DEVICE V escape(V position,V direction,V tangent,V viewNormal,float radius,float eps){
    // Exit on the illuminated side of the actual swept cylinder. Keep the
    // near distance below the gap between adjacent strands, including TT.
    V q=direction-tangent*dot(tangent,direction);
    V outward=dot(q,q)>1.e-12f?unit(q):viewNormal;
    V radial=unit(viewNormal-tangent*dot(tangent,viewNormal));
    float mu=dot(radial,outward);
    // For transmission the closest outward point is the second intersection
    // of the projected chord, i.e. reflect the impact point across its midline.
    return position+outward*(eps-2.f*radius*fminf(mu,0.f));
}
}
