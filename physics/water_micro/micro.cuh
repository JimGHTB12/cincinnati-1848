#pragma once
// Standalone arithmetic for CUDA, OptiX and CPU reference tests. SI units.
// Include CUDA vector types before this file. World +Y up, linear RGB.
#ifdef __CUDACC__
#define WM26 __host__ __device__ __forceinline__
#else
#include <cmath>
#define WM26 inline
#endif
namespace wm26 {
constexpr float tau=6.28318530718f, gravity=9.81f, tensionDensity=7.25e-5f;
WM26 float sqr(float x){return x*x;}
WM26 float clip(float x){return fminf(1.f,fmaxf(0.f,x));}
WM26 float lerp1(float a,float b,float w){return a+w*(b-a);}
WM26 float ramp(float a,float b,float x){float w=clip((x-a)/(b-a));return w*w*(3-2*w);}
WM26 float3 blend3(float3 a,float3 b,float w){
    return {lerp1(a.x,b.x,w),lerp1(a.y,b.y,w),lerp1(a.z,b.z,w)};
}
WM26 float3 scaled(float3 a,float s){return {a.x*s,a.y*s,a.z*s};}
WM26 float3 norm(float3 a){
    return scaled(a,1.f/sqrtf(fmaxf(1.e-16f,sqr(a.x)+sqr(a.y)+sqr(a.z))));
}
WM26 float hash(int i,int j,unsigned seed=0){
    unsigned h=unsigned(i)*0x9e3779b9u ^ unsigned(j)*0x85ebca6bu ^ seed;
    h^=h>>16; h*=0x7feb352du; h^=h>>15; h*=0x846ca68bu; h^=h>>16;
    return (h>>8)*0x1p-24f;
}
WM26 float grain(float x,float z,unsigned seed=0){
    int i=int(floorf(x)),j=int(floorf(z));
    float a=ramp(0,1,x-i),b=ramp(0,1,z-j);
    return lerp1(lerp1(hash(i,j,seed),hash(i+1,j,seed),a),
                 lerp1(hash(i,j+1,seed),hash(i+1,j+1,seed),a),b);
}
// Hale & Querry 1973, 25 C. Samples at 625,550,450 nm.
// n,k are measured. Bulk coefficients below use 4 pi k / lambda.
WM26 float3 indexRGB(){return {1.332f,1.333f,1.337f};}
WM26 float3 absorption(){
    return {2*tau*1.39e-8f/625e-9f,2*tau*1.96e-9f/550e-9f,2*tau*1.02e-9f/450e-9f};
}
WM26 float dielectric(float c,float n){
    c=clip(c);
    float d=sqrtf(n*n+c*c-1.f);
    return .5f*(sqr((c-d)/(c+d))+sqr((n*n*c-d)/(n*n*c+d)));
}
WM26 float3 fresnel(float cosine,float film=0){
    float3 n=indexRGB();
    // Sparse surface-active material changes short-wave damping more than
    // reflectance. Dilute coverage model, no assumed rainbow interference.
    float dn=.009f*clip(film);
    return {dielectric(cosine,n.x+dn),dielectric(cosine,n.y+dn),dielectric(cosine,n.z+dn)};
}
WM26 float3 interfaceRGB(float3 water,float3 reflection,float3 F){
    return {lerp1(water.x,reflection.x,F.x),lerp1(water.y,reflection.y,F.y),lerp1(water.z,reflection.z,F.z)};
}
// Nonlinear hydrostatic meniscus at a vertical wall. phi is tangent tilt
// above horizontal. y = 2 L sin(phi/2). Solve for u = sin(phi/2) using
// x/L = log(tan(phi0/4)/tan(phi/4)) + 2(cos(phi0/2)-cos(phi/2)).
struct Lip {float height,slope;};
WM26 Lip meniscus(float distance,float footprint,float contactCos=.78f){
    constexpr float L=.00271853f;
    float width=L+.36f*footprint;
    float d=fmaxf(0.f,distance)/width;
    if(d>10.f)return {0,0};
    float c0=sqrtf(.5f+.5f*sqrtf(1-sqr(fminf(.972f,clip(contactCos)))));
    float u0=sqrtf(1-c0*c0);
    if(u0<1e-6f)return {0,0};
    float u=u0*expf(-d);
    for(int i=0;i<3;++i){
        float c=sqrtf(1-u*u);
        float e=logf(u0*(1+c)/(u*(1+c0)))+2*(c0-c)-d;
        u=fmaxf(.35f*u,fminf(u0,u+e*u*c/(1-2*u*u)));
    }
    return {2*L*u*(L/width),-2*u*sqrtf(1-u*u)/(1-2*u*u)*sqr(L/width)};
}
WM26 float omega(float k){return sqrtf(gravity*k+tensionDensity*k*k*k);}
struct Wave {float h,dx,dz;};
// A small portion of the intercepted flow converges near the bow lap.
// The same rest-line focus locates the fine jet and its receding wet trace.
WM26 float focus(float u){
    return expf(-sqr((u-.51f)/.063f))+.46f*expf(-sqr((u-.385f)/.033f));
}
struct Runoff {float cover,bead,side;};
WM26 Runoff runoff(float3 rest,float t,float fp){
    bool port=rest.x<1.f;
    float age=t-(port?413.f:409.f)/24.f;
    if(age<=0||age>1.19f||rest.y<-.07f||rest.y>.193f||fp>.014f)return {};
    float u=port?(.43f-rest.x)/.39f:.5f+(2.295f-rest.x)/.32f;
    if(u<-.04f||u>1.04f||(port&&rest.z<.36f))return {};
    float x=rest.x+.0021f*sinf(59*rest.y+4*u)+.00088f*sinf(125*rest.y-11*u);
    float striae=grain(x*179,rest.z<0?2.3f:7.9f,723);
    float width=ramp(0,.014f,.014f-fp)*ramp(-.04f,.17f,u)*ramp(1.04f,.83f,u);
    float stage=.018f+(port?.48f:1.f)*(.023f+.043f*grain(22*u,3,813)+.061f*focus(u));
    float front=stage*ramp(.022f,.15f,age);
    float recession=fmaxf(0,age-.165f-.087f*striae);
    float head=front-(.072f+.129f*striae)*recession;
    float track=ramp(.48f,.92f,striae+.19f*grain(398*x,21*rest.y,33));
    float run=ramp(.013f+fp,-.004f-fp,rest.y-front);
    float wet=ramp(.012f+fp,-.005f-fp,rest.y-head);
    float bead=track*ramp(.009f+fp,.001f,fabsf(rest.y-head));
    float envelope=width*ramp(.017f,.111f,age)*ramp(1.16f,.53f,age);
    float slope=grain((x+.001f)*179,7.9f,723)-grain((x-.001f)*179,7.9f,723);
    return {clip(envelope*(wet*(.5f+.56f*track)+run*.26f)),bead*envelope,track*wet*slope*envelope};
}
WM26 void mode(Wave& w,float x,float z,float t,float fp,float k,float a,float phase,float slope){
    float cut=ramp(3.2f,.72f,k*fp);
    if(cut<=0)return;
    float ux=cosf(a),uz=sinf(a);
    float p=k*(x*ux+z*uz)-omega(k)*t+phase;
    float s=slope*cut;
    w.h+=s*sinf(p)/k;
    float g=s*cosf(p);
    w.dx+=g*ux; w.dz+=g*uz;
}
// Directional quadrature in the mean-current frame. #03 owns k<805.
// The optional long branch is ONLY for a standalone/flat input surface.
template<bool standalone=false>
WM26 Wave capillaries(float x,float z,float t,float fp,float film,float energy=1.f){
    Wave w={};
    if(fp>(standalone?.077f:.004f))return w;
    x+=.62f*t; z+=.029f*t;
    float env=energy*(.56f+.69f*grain(.93f*x,.93f*z,197));
    if(standalone){
        for(int i=0;i<18;++i){
            float k=tau/.15f*expf(.1633f*i);
            float a=.802f+1.98f*(hash(i,38)-.5f);
            mode(w,x,z,t,fp,k,a,tau*hash(i,17),env*.0062f/(1+.0012f*k));
        }
    }
    env*=1-.83f*clip(film);
    // Inferred residual spectrum. Shorter modes dissipate rapidly.
    #ifdef __CUDACC__
    #pragma unroll
    #endif
    for(int i=0;i<14;++i){
        float k=i==13?tau/.001f:806.f*expf(.158f*i);
        float a=.802f+2.31f*(hash(i,81)-.5f);
        mode(w,x,z,t,fp,k,a,tau*hash(i,74),env*.0034f*powf(806.f/k,1.21f));
    }
    return w;
}
// Backtrace only a bounded age. Crossfade two staggered material patches
// so spatial shear never accumulates t*grad(velocity) over the whole shot.
struct Tracer {float film,foam;};
WM26 Tracer tracer(float x,float z,float t,float vx,float vz,float edge,float foam,float fp){
    if(fp>.045f|| (fabsf(edge)>2.f&&foam<.0001f))return {0,foam};
    float nearHull=ramp(1.75f,.02f,fabsf(edge));
    float sum=0,oil=0;
    for(int j=0;j<2;++j){
        float phase=t*.673f+j*.5f;
        int loop=int(floorf(phase));
        float age=phase-loop;
        float weight=1-fabsf(2*age-1);
        weight=weight*weight*(3-2*weight);
        float u=x-vx*(age/.673f),v=z-vz*(age/.673f);
        unsigned seed=unsigned(2*loop+j)*113u+917u;
        float warp=grain(u*2.83f,v*3.8f,seed)-.5f;
        float fold=grain(u*6.6f+2*warp,v*13.4f,seed+3)-.5f;
        float strand=v+.126f*warp+.034f*fold;
        float soap=ramp(.48f,.87f,grain(2.3f*u,9.1f*strand,seed+9)+.22f*fold);
        oil+=weight*soap;
        if(foam<=0)continue;
        float whorl=grain(14.f*u-6.f*v,19.f*strand+11.f*u,seed+21);
        float line=grain(13.f*u+7*v,29.f*strand+1.49f*whorl,seed+7);
        float ropes=ramp(.53f,.91f,line+.37f*fold+.25f*(whorl-.5f));
        // Sparse clusters only where bubbles collected. Do not populate
        // every lattice site. Enumerate neighbours to keep circular rims
        // intact across cell boundaries. Radii 0.4–2.1 mm.
        float cells=0;
        if(fp<.0038f&&ropes>.04f){
            float a=70.f*u+37.f*v,b=70.f*v-37.f*u;
            int i=int(floorf(a)),k=int(floorf(b));
            for(int l=-1;l<=1;++l)for(int m=-1;m<=1;++m){
                int x=i+l,z=k+m;
                if(hash(x,z,seed+8)<.68f)continue;
                float r=.034f+.132f*sqr(hash(x,z,seed+5));
                float d=sqrtf(sqr(a-x-hash(x,z,seed))+sqr(b-z-hash(x,z,seed+1)));
                float width=.018f+fp*42.f;
                float rim=ramp(width,0,fabsf(d-r))*(.018f/width);
                cells+=.5f*ramp(r+width,r-width,d)+6.f*rim;
            }
        }
        sum+=weight*(.09f+ropes*(1.7f+lerp1(cells,.06f,ramp(.0009f,.0038f,fp))));
    }
    return {nearHull*oil,clip(foam*lerp1(sum,1,ramp(.002f,.037f,fp)))};
}
struct Coat {float saturation,film,climb,algae,mineral,drip;};
// u and v are rest-space surface distances. y and the two levels are
// world elevations. Rest height anchors old stains when the wave retreats.
WM26 Coat stain(float u,float v,float y,float waterY,float highY,float fp,
                float porosity,float cavity,float splash=0){
    float coarse=grain(3.1f*u,1.8f*v,51);
    float web=grain(u*13.3f+coarse,v*9.3f,17);
    float flank=u+.0045f*grain(u*39,v*15,50)+.0016f*grain(u*27,v*44,60);
    float run=grain(flank*87.f,4.7f*v,179);
    float detail=ramp(.007f,.0005f,fp);
    float pores=lerp1(.5f,grain(251*flank,133*v,341),detail);
    float wick=clip(.37f*coarse+.21f*web+.19f*run+.23f*porosity+.21f*cavity+.11f*(pores-.5f));
    float climb=.15f+.30f*ramp(.18f,.86f,wick);
    float above=y-fmaxf(waterY,highY);
    float wet=ramp(climb+.5f*fp,.42f*climb-.5f*fp,above);
    float fresh=y-waterY;
    float rivulet=ramp(.64f,.88f,run+.18f*(pores-.5f))*ramp(.036f,.005f,fp);
    float drip=rivulet*ramp(climb,.038f,above);
    float contact=ramp(.034f+.042f*web+fp,.003f-fp,fresh);
    float film=clip(contact+.35f*wet*(.16f+.60f*web+.36f*cavity)+drip+.42f*splash);
    float old=v-.069f-.061f*coarse-.017f*web-.009f*pores;
    float algae=ramp(.035f+fp,-.016f,old)*ramp(.41f,.84f,.52f*web+.4f*pores+.28f*run);
    float mineral=ramp(.013f+.5f*fp,.001f,fabsf(old))*ramp(.36f,.72f,web+.23f*pores);
    return {clip(wet+splash),film,climb,algae,mineral,drip};
}
WM26 void apply(Coat w,float3& base,float& rough,float3& f0){
    float loss=.45f+.15f*w.film;
    base=scaled(base,1-w.saturation*loss);
    base=blend3(base,{.029f,.036f,.009f},.53f*w.algae);
    base=blend3(base,{.164f,.107f,.049f},.25f*w.mineral);
    rough=lerp1(rough,.18f-.12f*w.film,w.saturation);
    f0=blend3(f0,fresnel(1),w.film);
}
} // wm26
#undef WM26
