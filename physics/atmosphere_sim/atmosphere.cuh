#pragma once
#define ATM_LIFE39 1
// CUDA device ABI. Include after the CUDA vector & texture intrinsics.
// Directions point AWAY from the eye, world units are meters.
namespace atm1848 {
constexpr int maxRegions=32;
struct Region {
    float3 origin; float h;
    int nx,ny,nz; float phase;
    unsigned long long density, occupancy;
};
struct Scene {
    float t, windX, windZ, cloudSpeed;
    float dry, wet, soot, base;
    unsigned long long atmosphere, cloud, shadow;
    int count; float flags; // bit 0 regional aerosols, bit 1 local radiance table, bit 2 valley, bit 3 region index
    Region r[maxRegions];
    unsigned long long detail, motion[maxRegions][2];
    unsigned long long diffuse; // present only with flags & 2

};
#define ATM_D __device__ __forceinline__
ATM_D float3 v(float a){return make_float3(a,a,a);}
ATM_D float3 add(float3 a,float3 b){return make_float3(a.x+b.x,a.y+b.y,a.z+b.z);}
ATM_D float3 sub(float3 a,float3 b){return make_float3(a.x-b.x,a.y-b.y,a.z-b.z);}
ATM_D float3 mul(float3 a,float b){return make_float3(a.x*b,a.y*b,a.z*b);}
ATM_D float3 rgb(float3 a,float3 b){return make_float3(a.x*b.x,a.y*b.y,a.z*b.z);}
ATM_D float dot3(float3 a,float3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
ATM_D float sat(float x){return fminf(fmaxf(x,0.f),1.f);}
ATM_D float3 mix3(float3 a,float3 b,float t){return add(a,mul(sub(b,a),t));}
ATM_D float3 sun(){return make_float3(-.51177605f,.66366514f,.54555830f);}
ATM_D float3 beam(){return make_float3(1.43f,1.227f,.971f);}
ATM_D float phase4(float g,float u){
    float k=rsqrtf(fmaxf(1.e-6f,1.f+g*g-2.f*g*u));
    return (1.f-g*g)*k*k*k; // HG x 4 pi
}
ATM_D float3 sunDisk(float3 rd){
    return mul(beam(),dot3(rd,sun())>0.99998919f ? 46270.f:0.f);
}
ATM_D float3 local(const Scene* s,float3 a){
    return make_float3(s->windX*a.x+s->windZ*a.z,a.y,-s->windZ*a.x+s->windX*a.z);
}
constexpr float period=12288.f, thickness=1024.f;
ATM_D float layerSpan(float base){return base>2000.f ? 24576.f:period;}
ATM_D float cloudOnly(const void* ptr,float3 p){
    if(!ptr)return 1.f;
    const Scene* s=(const Scene*)ptr;
    float t=s->cloudSpeed*s->t;
    float x=p.x-sun().x*p.y/sun().y-s->windX*t;
    float z=p.z-sun().z*p.y/sun().y-s->windZ*t;
    float span=layerSpan(s->base);
    return tex2D<float>(s->shadow,x/span,z/span);
}
ATM_D float4 turbulence(const Scene* s,float3 x){
    return tex3D<float4>(s->detail,x.x,x.y,x.z);
}
ATM_D float3 vector(float4 t){return make_float3(t.x,t.y,t.z);}
ATM_D float3 clearSky(const Scene* s,float3 d){
    float4 c=tex2D<float4>(s->atmosphere,sqrtf(sat(d.y)),sqrtf(sat(.5f-.5f*dot3(sun(),d))));
    return make_float3(c.x,c.y,c.z);
}
ATM_D float3 upperSky(const void* ptr,float3 eye,float3 d){
    if(!ptr)return mix3(make_float3(.65f,.72f,.83f),make_float3(.22f,.27f,.34f),sqrtf(sat(d.y)));
    const Scene* s=(const Scene*)ptr;
    float3 back=clearSky(s,d);
    float span=layerSpan(s->base);
    if(d.y<=.023f)return back;
    float a=fmaxf(0.f,(s->base-eye.y)/d.y), b=fminf(24000.f,(s->base+thickness-eye.y)/d.y);
    float curvature=(int(s->flags)&1)?7.84806e-8f*(1.f-d.y*d.y):0.f;
    if((int(s->flags)&1)){
        // Stable positive root for the parabolic approximation to Earth's shell.
        float lo=fmaxf(0.f,s->base-eye.y), hi=lo+thickness;
        a=2.f*lo/(sqrtf(d.y*d.y+4.f*curvature*lo)+d.y);
        b=fminf(76000.f,2.f*hi/(sqrtf(d.y*d.y+4.f*curvature*hi)+d.y));
    }
    if(b<=a)return back;
    float3 p=add(eye,mul(d,a));
    p.x-=s->windX*s->cloudSpeed*s->t; p.z-=s->windZ*s->cloudSpeed*s->t;
    p.y-=s->base;
    float mu=dot3(sun(),d);
    bool thin=s->base>2000.f;
    // The ice phase includes diffuse and weak backscattering components.
    // Liquid cumulus droplets have a much sharper forward lobe.
    float hg=.25f*(thin ? .58f*phase4(.76f,mu)+.17f*phase4(-.32f,mu)+.25f*phase4(.23f,mu)
                         : .83f*phase4(.82f,mu)+.14f*phase4(-.19f,mu)+.03f*phase4(.96f,mu));
    float dl=thin ? fminf(28.f,15.f/d.y) : 16.f;
    float T=1.f,L=0.f,M=0.f;
    for(float l=.5f*dl;l<b-a && T>.003f;l+=dl){
        float3 q=add(p,mul(d,l));
        q.y+=curvature*(a+l)*(a+l);
        float shear=(q.y/thickness-.35f)*s->t*.56f;
        q.x-=shear*s->windX;
        q.z-=shear*s->windZ;
        float4 f=tex3D<float4>(s->cloud,q.x/span,q.z/span,q.y/thickness);
        if(f.x<=0.f){
#ifndef ATM_DENSE_SKY
            // Entire steps only, so the quadrature sequence stays unchanged.
            l+=dl*floorf(fmaxf(0.f,-f.w)/dl);
#endif
            continue;
        }
        // Smaller eddies erode the cloud boundary in three spatial dimensions.
        if(thin){
            // Correlated microstructure in the ice field. Coordinates follow
            // the same wind and settling layer as the large-scale humidity.
            float3 x=make_float3((q.x+.29f*q.z)/1187.f,q.y/810.f,(q.z-.29f*q.x)/2690.f);
            float4 ice=turbulence(s,x);
            float4 grain=turbulence(s,mul(x,3.11f));
            float fluct=.81f*ice.w+.61f*grain.w;
            f.x*=fmaxf(0.f,1.f+fluct);
        }else if(f.x>.00055f){
        float4 broad=turbulence(s,mul(q,1.f/1170.f));
        float4 fine=turbulence(s,mul(q,1.f/292.f));
        float3 u=add(q,add(mul(vector(broad),49.f),mul(vector(fine),11.f)));
        f=tex3D<float4>(s->cloud,u.x/span,u.z/span,u.y/thickness);
        if(f.x<=0.f)continue;
        f.x=fmaxf(0.f,1.43f*f.x-.00092f+.0025f*broad.w+.001f*fine.w);
        }
        if(f.x<=0.f)continue;
        float tr=__expf(-dl*f.x);
#if defined(ATM_DIRECT_CLOUD_CONTROL)
        L+=T*(1.f-tr)*hg*f.y;
#else
        L+=T*(1.f-tr)*(hg*f.y+f.z);
#endif
        M+=T*(1.f-tr)*f.w;
        T*=tr;
    }
    if(T==1.f)return back;
    // Foreground Beer attenuation by species. Three-node quadrature follows
    // Earth's curvature. The direct beam at altitude is stronger and less red.
    float3 R=make_float3(7.5e-6f,13.7e-6f,30.9e-6f);
    float3 A=mul(make_float3(.932f,1.f,1.106f),s->dry);
    float rm=0.f,am=0.f;
    #pragma unroll
    for(int j=0;j<3;++j){
        float l=a*(.5f+.38729833f*(j-1));
        float h=fmaxf(0.f,eye.y+d.y*l+curvature*l*l);
        float w=j==1?.4444444f:.27777778f;
        rm+=w*__expf(-h/8000.f);am+=w*__expf(-h/1100.f);
    }
    float3 tau=add(mul(R,a*rm),mul(A,a*am));
    float3 front=make_float3(__expf(-tau.x),__expf(-tau.y),__expf(-tau.z));
    float h=s->base+.41f*thickness;
    float3 gain=add(mul(R,8000.f*(1.f-__expf(-h/8000.f))/sun().y),
                    mul(A,1100.f*(1.f-__expf(-h/1100.f))/sun().y));
    float3 solar=rgb(beam(),make_float3(__expf(gain.x),__expf(gain.y),__expf(gain.z)));
    float3 light=add(mul(solar,L),mul(make_float3(.218f,.263f,.349f),M));
    float fade=(int(s->flags)&1)?sat((76000.f-a)/18000.f):sat((24000.f-a)/4500.f);
    return add(back,mul(rgb(front,sub(light,mul(back,1.f-T))),fade));
}
// Mean exponential vertical density over a finite ray, stable at the horizon.
ATM_D float column(float lo,float dh,float invH){
    float x=dh*invH;
    return __expf(-lo*invH)*(x<.002f ? 1.f-.5f*x:(1.f-__expf(-x))/x);
}
// The broad g=0.5 angular source is also the diffuse part of the
// near-field soot phase. Undo the atmospheric aerosol albedo for that use.
ATM_D float2 diffuseUv(float3 d,float u){
    float x=(u-sun().y*d.y)*rsqrtf(1.f-sun().y*sun().y);
    return make_float2(.5f+(.5f-1.f/128.f)*x,.25f+(.25f-1.f/256.f)*d.y);
}
// The last motion pair is spare below the 32-source limit. Its first
// handle can then carry the valley field, preserving the 2128-byte ABI.
// Older descriptors never set flag 4 and use the analytic profile.
#define ATM_HAS_BASIN 1
constexpr int valleyX=480,valleyZ=320,valleyY=64;
constexpr float valleyTop=315.f;
ATM_D unsigned long long basinHandle(const Scene* s){
    return s && (int(s->flags)&4) && s->count<maxRegions?s->motion[maxRegions-1][0]:0;
}
ATM_D float3 basinCoord(float3 p){
    return make_float3((p.x+2560.f)/16.f,(p.z+3328.f)/16.f,fmaxf(.5f,p.y/5.f+.5f));
}
ATM_D float4 basinRead(unsigned long long handle,float3 p){
    float3 q=basinCoord(p);
    return tex3D<float4>(handle,q.x,q.y,q.z);
}
// Move aerosol into a shallower inversion when the air aloft is cleaner.
// The surface coefficient remains continuous across AOD choices.
ATM_D float surfaceAerosol(const Scene* s){
    return (int(s->flags)&1)?fmaxf(0.f,.000066f-s->dry):0.f;
}
ATM_D float regionalSun(const Scene* s,float3 p){
    unsigned long long grid=basinHandle(s);
    if(!grid)return 1.f;
    float T=1.f-sat(basinRead(grid,p).z);
    return T*__expf(-surfaceAerosol(s)*120.f*__expf(-fmaxf(0.f,p.y)/120.f)/sun().y);
}
ATM_D float3 integralWeight(float3 tau,float3 trans){
    return make_float3(tau.x<.002f?1.f-.5f*tau.x:(1.f-trans.x)/tau.x,
                       tau.y<.002f?1.f-.5f*tau.y:(1.f-trans.y)/tau.y,
                       tau.z<.002f?1.f-.5f*tau.z:(1.f-trans.z)/tau.z);
}
ATM_D float3 attenuate(float3 tau){
    return make_float3(__expf(-tau.x),__expf(-tau.y),__expf(-tau.z));
}
template<bool background>
ATM_D float3 pathAir(const Scene* s,float3 eye,float3 d,float len,float3 c,float3* trans=nullptr){
    float y=fmaxf(0.f,eye.y), y1=fmaxf(0.f,eye.y+d.y*len);
    float lo=fminf(y,y1), dh=fabsf(y-y1);
    float r=len*column(lo,dh,1.f/8000.f);
    float m0=len*s->dry*column(lo,dh,1.f/1100.f);
    float m=m0,sm=0.f,regionalT=1.f;
    unsigned long long grid=basinHandle(s);
    if(grid){
        float added=0.f,carbon=0.f,shadow=0.f;
        int n=min(24,1+int(len/78.f));
        // Higher angles cross a shallow surface layer in a short distance.
        n=max(n,min(20,1+int(dh/12.f)));
        float stride=len/n;
        for(int i=0;i<n;++i){
            float3 p=add(eye,mul(d,(i+.5f)*stride));
            float4 rho=basinRead(grid,p);
            added+=rho.x;carbon+=rho.y;
            shadow+=rho.z;
        }
        m+=added*stride;sm=carbon*stride;
        float local=surfaceAerosol(s)*column(lo,dh,1.f/120.f);
        m+=local*len;
        regionalT=(1.f-shadow/n)*__expf(-local*120.f/sun().y);
    }else{
        m+=len*s->wet*column(lo,dh,1.f/9.f);
        sm=len*s->soot*column(lo,dh,1.f/82.f);
        if((int(s->flags)&1)){
            // Elevated industrial aerosol above settled streets, and moisture
            // confined to the water-side reach. Integrate the column at midpoints.
            float elevated=0,river=0;
            #pragma unroll
            for(int i=0;i<6;++i){
                float3 p=add(eye,mul(d,len*((i+.5f)/6.f)));
                float h=fmaxf(0.f,p.y);
                float valley=sat((-p.z-250.f)/320.f)*sat((1820.f+p.z)/420.f);
                elevated+=valley*__expf(-.000061f*(h-77.f)*(h-77.f));
                // Most river moisture stays in a shallow surface layer. A broader
                // moist layer occupies the wooded south bank, above the water.
                float water=sat((p.z+15.f)/80.f)*sat((485.f-p.z)/100.f);
                float grove=sat((p.z-320.f)/145.f)*sat((1150.f-p.z)/390.f);
                river+=.4f*water*__expf(-h/7.5f)+grove*__expf(-h/88.f);
            }
            sm+=.000075f*len*elevated/6.f;
            m+=.000117f*len*river/6.f;
        }
    }
    float3 tauR=mul(make_float3(.0000058f,.0000135f,.0000331f),r);
    float3 tauM=mul(make_float3(.932f,1.f,1.106f),m);
    float3 tauS=mul(make_float3(1.f,1.04f,1.12f),sm);
    float3 tau=add(tauR,add(tauM,tauS));
    float3 tr=make_float3(__expf(-tau.x),__expf(-tau.y),__expf(-tau.z));
    if(trans)*trans=tr;
    float u=::atm1848::dot3(sun(),d);
    float vis=1.f;
    if(len>120.f){
        // Sun visibility along the ray resolves low-contrast shafts over the skyline.
        float a=0.f;
        #pragma unroll
        for(int i=0;i<6;++i)a+=cloudOnly(s,add(eye,mul(d,len*((i+.5f)/6.f))));
        vis=a/6.f;
    }
    // Integrate each species with its own phase and single-scatter albedo.
    // The spectral diffuse source comes from the same five-order angular
    // solve that lights the sky. No constant fog colour or distance grading.
    float3 dR=make_float3(.137f,.167f,.195f),dM=dR;
    if(int(s->flags)&2){
        float2 uv=diffuseUv(d,u);
        dR=vector(tex2D<float4>(s->diffuse,uv.x,uv.y));
        dM=vector(tex2D<float4>(s->diffuse,uv.x,uv.y+.5f));
    }
    float3 E=mul(beam(),vis*regionalT);
    float3 Ray=add(dR,mul(E,.1875f*(1.f+u*u)));
    float phase=.25f*(.90f*phase4(.81f,u)+.10f*phase4(-.21f,u));
    float3 Mie=add(dM,mul(E,.946f*phase));
    float3 soot=rgb(make_float3(.34f,.28f,.22f),add(dM,mul(E,.25f*phase4(.47f,u))));
    float3 integral=add(rgb(Ray,tauR),add(rgb(Mie,tauM),rgb(soot,tauS)));
    float3 inscatter=rgb(integral,integralWeight(tau,tr));
    if(background){
        // The extraterrestrial/background solution already includes clear
        // molecules and dry aerosol from the eye to the far end of this
        // segment. Replace exactly that segment with the mixed medium.
        float3 clearM=mul(make_float3(.932f,1.f,1.106f),m0);
        float3 clearTau=add(tauR,clearM);
        float3 clearLight=add(rgb(Ray,tauR),rgb(Mie,clearM));
        float3 clearE=rgb(clearLight,integralWeight(clearTau,attenuate(clearTau)));
        float3 excessT=attenuate(sub(tau,clearTau));
        return add(inscatter,rgb(excessT,sub(c,clearE)));
    }
    return add(rgb(c,tr),inscatter);
}
ATM_D float3 air(const Scene* s,float3 eye,float3 d,float len,float3 c,float3* trans=nullptr){
    return pathAir<false>(s,eye,d,len,c,trans);
}
ATM_D float3 throughValley(const Scene* s,float3 eye,float3 d,float3 high){
    if(!basinHandle(s)||eye.y>=valleyTop)return high;
    float l=fminf(4700.f,(valleyTop-fmaxf(0.f,eye.y))/fmaxf(.0001f,d.y));
    return pathAir<true>(s,eye,d,l,high);
}
ATM_D float3 sky(const void* ptr,float3 eye,float3 d){
    return throughValley((const Scene*)ptr,eye,d,upperSky(ptr,eye,d));
}
ATM_D float3 cloudless(const Scene* s,float3 eye,float3 d){
    return throughValley(s,eye,d,clearSky(s,d));
}
ATM_D float3 invdir(float3 a){
    return make_float3(1.f/(a.x==0?1.e-20f:a.x),1.f/(a.y==0?1.e-20f:a.y),1.f/(a.z==0?1.e-20f:a.z));
}
ATM_D float interval(const Region& r,float3 o,float3 inv,float& farT){
    float3 a=rgb(mul(o,-1.f),inv);
    float3 b=rgb(sub(mul(make_float3(r.nx,r.ny,r.nz),r.h),o),inv);
    farT=fminf(fmaxf(a.x,b.x),fminf(fmaxf(a.y,b.y),fmaxf(a.z,b.z)));
    return fmaxf(fminf(a.x,b.x),fmaxf(fminf(a.y,b.y),fminf(a.z,b.z)));
}
ATM_D float skip(float3 q,float3 dir,float3 inv){
    float3 a=make_float3(floorf(q.x*.125f)+(dir.x>0),floorf(q.y*.125f)+(dir.y>0),floorf(q.z*.125f)+(dir.z>0));
    float3 t=rgb(sub(mul(a,8.f),q),inv);
    return fmaxf(.5f,.001f+fminf(t.x,fminf(t.y,t.z)));
}
// Bit j is a conservative candidate for region j. The upper 1024 rows
// cover the sun projection at y=0. Six additional rows are prefix/suffix
// overlap tests for the bounding interval of an arbitrary ray segment.
constexpr int regionBinCount=1024;
ATM_D unsigned allRegions(const Scene* s){
    return s->count>=maxRegions?0xffffffffu:((1u<<s->count)-1u);
}
ATM_D unsigned long long regionIndex(const Scene* s){
#ifdef ATM_DENSE_REGIONS
    return 0;
#else
    return (int(s->flags)&8)&&s->count<maxRegions?s->motion[maxRegions-1][1]:0;
#endif
}
ATM_D float binUV(float x){return x*.0001220703125f+.5f;}
ATM_D unsigned solarRegions(const Scene* s,float3 p){
    if(!s->count)return 0;
    auto index=regionIndex(s);
    if(!index)return allRegions(s);
    float x=binUV(p.x-sun().x*p.y/sun().y);
    float z=binUV(p.z-sun().z*p.y/sun().y);
    if(x<=0||x>=1||z<=0||z>=1)return 0;
    return tex2D<unsigned>(index,x,z*(regionBinCount/float(regionBinCount+6)));
}
ATM_D unsigned axisRegions(unsigned long long index,int axis,float a,float b){
    float row=regionBinCount+2*axis+.5f;
    float v=1.f/(regionBinCount+6);
    return tex2D<unsigned>(index,binUV(fmaxf(a,b)),row*v)
          &tex2D<unsigned>(index,binUV(fminf(a,b)),(row+1.f)*v);
}
ATM_D unsigned rayRegions(const Scene* s,float3 p,float3 d,float length){
    if(!s->count)return 0;
    auto index=regionIndex(s);
    if(!index)return allRegions(s);
    float3 q=add(p,mul(d,length));
    unsigned mask=axisRegions(index,1,p.y,q.y);
    if(mask)mask&=axisRegions(index,0,p.x,q.x);
    if(mask)mask&=axisRegions(index,2,p.z,q.z);
    return mask;
}
// Solar attenuation from the actual density fields. Surface shading calls
// this path. Volume in-scattering already contains the local solar visibility
// and uses cloudOnly to avoid applying self-occlusion again.

#ifdef ATM_LIFE39
} // namespace atm1848
// Lumen declares a global Scene before including atmosphere.
namespace vl39 { using atm1848::Scene; using atm1848::vector; }
#include "../volumetric_life/transport.cuh"
namespace atm1848 {
ATM_D float plumeShadow(const void* ptr,float3 p){
    if(!ptr)return 1.f;
    vl39::RNG rng{0};float3 tr=v(1.f);
    vl39::walk<vl39::March,true>((const Scene*)ptr,p,sun(),1.e5f,v(0.f),.5f,tr,rng,nullptr);
    return tr.x;
}
ATM_D float cloudShadow(const void* ptr,float3 p){
#ifdef ATM_CLOUD_ONLY
    return cloudOnly(ptr,p);
#else
    return vl39::cloudShadow(ptr,p);
#endif
}
ATM_D float3 composite(const void* ptr,float3 eye,float3 rd,float dist,float3 c,float jitter01,float3* trans=nullptr){
    return vl39::composite(ptr,eye,rd,dist,c,jitter01,trans);
}
#else
ATM_D float plumeShadow(const void* ptr,float3 p){
    if(!ptr)return 1.f;
    const Scene* s=(const Scene*)ptr;
    unsigned mask=solarRegions(s,p);
    if(!mask)return 1.f;
    float3 dir=local(s,sun()), inv=invdir(dir);
    float tau=0.f;
    for(;mask;mask&=mask-1){
        int i=__ffs(mask)-1;
        const Region& r=s->r[i];
        float3 origin=local(s,sub(p,r.origin));
        float end;
        float begin=fmaxf(0.f,interval(r,origin,inv,end));
        if(end<=begin)continue;
        float3 q0=mul(add(origin,mul(dir,begin)),1.f/r.h);
        float n=(end-begin)/r.h;
        constexpr float step=.78f;
        for(float u=.5f*step;u<n;){
            float3 q=add(q0,mul(dir,u));
            if(tex3D<float>(r.occupancy,q.x*.125f,q.y*.125f,q.z*.125f)==0.f){
                u+=skip(q,dir,inv);continue;
            }
            float4 f=tex3D<float4>(r.density,q.x,q.y,q.z);
            tau+=step*r.h*(f.x+f.y);
            if(tau>8.f)return 0.f;
            u+=step;
        }
    }
    return __expf(-tau);
}
ATM_D float cloudShadow(const void* ptr,float3 p){
#ifdef ATM_CLOUD_ONLY
    return cloudOnly(ptr,p);
#else
    return cloudOnly(ptr,p)*regionalSun((const Scene*)ptr,p)*plumeShadow(ptr,p);
#endif
}
ATM_D float3 composite(const void* ptr,float3 eye,float3 rd,float dist,float3 c,float jitter01,float3* trans=nullptr){
    if(trans)*trans=v(1.f);
    if(!ptr || dist<=0.f)return c;
    const Scene* s=(const Scene*)ptr;
    bool miss=dist>=1.e5f;
    float3 out=miss?c:air(s,eye,rd,dist,c,trans);
    unsigned mask=rayRegions(s,eye,rd,dist);
    if(!mask)return out;
    float3 dir=local(s,rd),inv=invdir(dir);
    float mu=dot3(rd,sun());
    float coal=.25f*phase4(.47f,mu),water=.25f*(.89f*phase4(.78f,mu)+.11f*phase4(-.25f,mu));
    // Integrate far to near. Each region is one dynamically lit volume.
    while(mask){
        int best=-1;
        float end=0,begin=0;
        float3 o=v(0.f);
        for(unsigned active=mask;active;active&=active-1){
            int i=__ffs(active)-1;
            const Region& r=s->r[i];
            float3 org=local(s,sub(eye,r.origin)); float f;
            float a=fmaxf(0.f,interval(r,org,inv,f));
            f=fminf(f,dist);
            if(f>begin && a<f && (best<0 || a>begin)){
                best=i; begin=a; end=f; o=org;
            }
        }
        if(best<0)break;
        mask&=~(1u<<best);
        const Region& r=s->r[best];
        float step=.58f;
        float age=s->t*1.5f;
        float weight=.5f-.5f*__cosf(6.2831853f*age);
        float3 p=mul(add(o,mul(dir,begin)),1.f/r.h);
        float T=1.f,Lc=0.f,Lv=0.f,Ac=0.f,Av=0.f,moment=0.f;
        for(float u=step*sat(jitter01);u<(end-begin)/r.h && T>.002f;){
            float3 q=add(p,mul(dir,u));
            if(tex3D<float>(r.occupancy,q.x*.125f,q.y*.125f,q.z*.125f)==0.f){
                u+=skip(q,dir,inv);continue;
            }
            float4 f=tex3D<float4>(r.density,q.x,q.y,q.z);
            if(f.x+f.y>1.e-6f && s->motion[best][0]){
                float3 A=vector(tex3D<float4>(s->motion[best][0],q.x,q.y,q.z));
                float3 B=vector(tex3D<float4>(s->motion[best][1],q.x,q.y,q.z));
                float3 p0=mul(q,r.h);
                float3 a0=mul(sub(p0,A),.365f);
                float3 a1=mul(sub(p0,B),.365f);
                float4 n0=turbulence(s,a0),n1=turbulence(s,a1);
                float3 warp=mix3(vector(n1),vector(n0),weight);
                float3 x=add(q,mul(warp,1.16f));
                f=tex3D<float4>(r.density,x.x,x.y,x.z);
                float m=.5f*(n1.w+weight*(n0.w-n1.w));
                m+=.22f*(weight*turbulence(s,mul(a0,2.87f)).w+(1.f-weight)*turbulence(s,mul(a1,2.87f)).w);
                float amp=fmaxf(.02f,1.f+1.64f*m);
                f.x*=amp;f.y*=amp;
            }
            float k=f.x+f.y;
            if(k>1.e-6f){
                float tr=__expf(-k*r.h*step), w=T*(1.f-tr);
                float a=w*f.x/k,b=w-a;
                Lc+=a*f.z; Lv+=b*f.z;
                Ac+=a*f.w; Av+=b*f.w;
                moment+=w*u;
                T*=tr;
            }
            u+=step;
        }
        if(T<.999999f){
            float l=begin+moment*r.h/(1.f-T);
            float3 sampleAt=add(eye,mul(rd,l));
            float shadow=cloudOnly(ptr,sampleAt)*regionalSun(s,sampleAt);
            float3 ambient=make_float3(.14f,.17f,.20f);
            if(int(s->flags)&2){
                float2 uv=diffuseUv(rd,mu);
                ambient=mul(vector(tex2D<float4>(s->diffuse,uv.x,uv.y+.5f)),1.f/.946f);
            }
            float3 smoke=rgb(make_float3(.263f,.224f,.2f),add(mul(beam(),coal*Lc*shadow),mul(ambient,Ac)));
            float3 steam=add(mul(beam(),shadow*((water+.185f)*Lv)),mul(make_float3(.557f,.615f,.698f),Av));
            float3 layer=mul(add(smoke,steam),1.f/(1.f-T));
            out=mix3(air(s,eye,rd,l,layer),out,T);
            if(trans)*trans=mul(*trans,T);
        }
    }
    return out;
}
#endif
// One pass for a path tracer: L_final = emission + transmission * L_surface.
ATM_D float3 transport(const void* ptr,float3 eye,float3 rd,float dist,float jitter01,float3& transmission){
    return composite(ptr,eye,rd,dist,v(0.f),jitter01,&transmission);
}
#undef ATM_D
}
