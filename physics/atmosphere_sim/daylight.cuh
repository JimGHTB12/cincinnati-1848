#pragma once
#include "clear_air.cuh"
namespace atm1848 {
__device__ float herm(float x){return x*x*(3.f-2.f*x);}
__device__ float lerpf(float a,float b,float s){return a+(b-a)*s;}
__device__ unsigned hash32(unsigned v){
    v^=v>>16; v*=0x7feb352du; v^=v>>15; v*=0x846ca68bu;
    return v^(v>>16);
}
__device__ float val(int x,int y,int z,int n){
    x=(x%n+n)%n; y=(y%n+n)%n; z=(z%n+n)%n;
    return float(hash32(319931u*x+4197289u*y+88433u*z+71171u))*2.3283064365e-10f;
}
// Periodic world-space lattice. Horizon and upwind terrain see the same cloud shadows.
__device__ float noise(float3 p,int n){
    float3 q=mul(p,n);
    int x=int(floorf(q.x)), y=int(floorf(q.y)), z=int(floorf(q.z));
    float a=herm(q.x-x),b=herm(q.y-y),c=herm(q.z-z);
    float lo=lerpf(lerpf(val(x,y,z,n),val(x+1,y,z,n),a),
                   lerpf(val(x,y+1,z,n),val(x+1,y+1,z,n),a),b);
    float hi=lerpf(lerpf(val(x,y,z+1,n),val(x+1,y,z+1,n),a),
                   lerpf(val(x,y+1,z+1,n),val(x+1,y+1,z+1,n),a),b);
    return lerpf(lo,hi,c);
}
__device__ float3 coord(int i,int n,int h){
    return make_float3(((i%n)+.5f)/n,((i/n/n)+.5f)/h,((i/n%n)+.5f)/n);
}
// Seamless 3D octave field. Four decorrelated channels, all in material space.
__global__ void micro(float4* dst,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    float3 q0=coord(i,n,n);
    float3 p=make_float3(q0.x,q0.z,q0.y);
    float4 out;
    for(int j=0;j<4;++j){
        float3 q=add(p,make_float3(j*.31f,2.3f*j,.47f*j));
        float f=1.78f*(noise(q,6)-.5f)+1.13f*(noise(q,13)-.5f)+.71f*(noise(q,27)-.5f)+.47f*(noise(q,57)-.5f);
        (&out.x)[j]=f;
    }
    dst[i]=out;
}
// Elevated transverse filaments in a shallow moist layer. The two sheared
// principal directions have distinct correlation lengths. The mass tapers
// continuously to zero before reaching a horizontal wrap boundary.
__device__ float filament(float3 uv,float x0,float z0,float angle,float altitude){
    float x=uv.x-x0,z=uv.z-z0;
    x-=floorf(x+.5f);z-=floorf(z+.5f);
    float a=x*__cosf(angle)-z*__sinf(angle);
    float b=x*__sinf(angle)+z*__cosf(angle);
    float footprint=herm(sat(1.24f-a*a*7.5f-b*b*26.f));
    if(footprint<.0001f || fabsf(uv.y-altitude)>.29f)return 0;
    float3 q=make_float3(a+.37f,uv.y*.091f,b+.12f);
    float bend=noise(q,9)-.5f;
    float ridge=uv.y-altitude-.11f*bend-.073f*(noise(q,17)-.5f);
    float drift=.019f*__sinf(28.f*a+5.f*b)+.031f*bend-.072f*ridge;
    float3 p=make_float3(.61f*a+.11f,uv.y*.135f,3.8f*(b+drift)+.52f);
    p.z+=.023f*(noise(p,13)-.5f);
    float curl=.41f*(noise(q,5)-.5f)+.5f*noise(p,13)+.29f*noise(p,29)+.14f*noise(p,59)+.07f*noise(p,113);
    float w=sat((curl-.354f)*2.62f);
    float y=ridge+.035f*(noise(p,17)-.5f);
    float depth=.026f+.084f*w;
    return footprint*w*__expf(-y*y/(depth*depth));
}
// Sparse ice fallstreaks. Inverse characteristic from height to an
// irregular source layer with vertical wind shear and gravitational settling.
// Correlation lengths are independent along/across the wind. The smooth dry
// perimeter keeps every patch finite on a 24.576 km periodic horizontal grid.
__device__ float iceMass(float3 uv,float x0,float z0,float az,float y0,float seed){
    float x=uv.x-x0,z=uv.z-z0;
    x-=floorf(x+.5f);z-=floorf(z+.5f);
    if(x*x+z*z>.135f || fabsf(uv.y-y0)>.39f)return 0.f;
    float a=x*__cosf(az)-z*__sinf(az);
    float b=x*__sinf(az)+z*__cosf(az);
    float halo=herm(sat(1.24f-10.f*a*a-34.f*b*b));
    if(halo==0.f)return 0.f;
    float3 q=make_float3(a,seed,b);
    float depth=y0-uv.y+.15f*(noise(q,10)-.5f)+.05f*(noise(q,28)-.5f);
    if(depth<-.085f || depth>.30f)return 0.f;
    // Slow-settling crystals spend longer aloft. Fall distance determines
    // the particle's displacement at the formation level.
    float age=fmaxf(0.f,depth);
    a-=.16f*age+.69f*age*age;
    b+=.035f*age;
    q=make_float3(a,seed,b);
    float reservoir=.54f*noise(q,6)+.28f*noise(q,13)+.18f*noise(q,29);
    float source=herm(sat((reservoir-.43f)*5.6f));
    if(source<.001f)return 0.f;
    float3 wind=make_float3(.74f*a,seed+.09f*depth,b);
    float spanwise=.018f*(noise(wind,12)-.5f)+.004f*(noise(wind,39)-.5f);
    float3 small=make_float3(.83f*a+.23f,seed+.134f*depth,3.86f*(b+spanwise));
    float fiber=.5f*noise(small,19)+.32f*noise(small,43)+.18f*noise(small,97);
    float condensate=herm(sat((fiber+.19f*reservoir-.46f)*3.7f));
    float fade=__expf(-age*(9.5f+6.f*(1.f-source)));
    return source*halo*condensate*fade*herm(sat((depth+.085f)*14.f))*herm(sat((.30f-depth)*13.f));
}
__global__ void condensate(float4* dst,int n,int h,float threshold,float veil){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n*n*h)return;
    float3 uv=coord(i,n,h);
    float y=uv.y;
    float3 p=make_float3(uv.x+.347f-.016f*y,y*thickness/period+.213f,uv.z+.073f);
    float cover=.7f*noise(make_float3(p.x,.48f,p.z),6)+.3f*noise(make_float3(p.x,.23f,p.z),3);
    float3 bend=make_float3(noise(p,19),noise(p,23),noise(p,25));
    p=add(p,mul(sub(bend,v(.5f)),.026f));
    float lower=.106f+.09f*(bend.y-.5f);
    float top=.2f+.76f*cover;
    float a=.46f*cover+.54f*noise(p,13);
    float erosion=.215f*noise(p,29)+.152f*noise(p,61)+.093f*noise(p,122)
                 +.042f*noise(p,239)+.024f*noise(p,454);
    float envelope=fmaxf(0.f,(y-.26f)/(top-.18f));
    float wet=a+erosion-.263f-threshold-.29f*envelope*envelope;
    wet*=herm(sat((y-lower)*10.f))*herm(sat((top-y)*6.f));
    float extinction=.048f*sat(wet*5.85f);
    if(threshold>.75f){
        // Traces only. Leave a large dry overhead area per the clear register.
        float nw=iceMass(uv,-.14f,-.26f,.36f,.72f,.118f);
        float east=iceMass(uv,.328f,-.166f,.17f,.63f,.39f);
        float sw=iceMass(uv,-.31f,.28f,.25f,.49f,.812f);
        float west=iceMass(uv,-.41f,-.05f,.54f,.45f,.611f);
        float light=iceMass(uv,-.097f,.131f,.48f,.66f,.389f);
        float distant=iceMass(uv,.198f,.386f,.33f,.51f,.25f);
        extinction=veil*.00221f*(.61f*nw+.45f*east+.75f*sw+.68f*west+.104f*light+.75f*distant);
    }
    if(threshold<.60f){
        // Broken stratocumulus. Large correlated cells, irregular flat base,
        // small saturated turrets, thin transverse fallstreaks above them.
        float3 horizontal=make_float3(uv.x,.295f,uv.z);
        float bank=.58f*noise(horizontal,4)+.42f*noise(horizontal,8);
        float core=.50f*bank+.34f*noise(p,11)+.16f*noise(p,21);
        float detail=erosion-.263f;
        float moisture=noise(make_float3(uv.x,.723f,uv.z),3);
        float feet=.065f+.24f*moisture+.128f*(noise(horizontal,9)-.5f)+.05f*(bend.z-.5f);
        float height=.16f+.63f*sat((core-.33f)*2.65f)+.10f*bend.x;
        float profile=herm(sat((y-feet)*15.f))*herm(sat((height-y)*7.1f));
        float crown=fmaxf(0.f,(y-.24f)/(height+.04f));
        float condensate=sat((core+detail-.531f-.29f*crown*crown)*5.6f);
        // Maintain an unobscured beam over Broadway at this instant.
        float x=uv.x-floorf(uv.x+.5f),z=uv.z-floorf(uv.z+.5f);
        float gap=herm(sat(((x+.094f)*(x+.094f)+(z-.085f)*(z-.085f)-.018f)*69.f));
        // A tongue of drier air breaks the western bank into separate towers.
        float u=uv.x+.334f, v0=uv.z+.102f;
        u-=floorf(u+.5f);v0-=floorf(v0+.5f);
        float dry=__expf(-42.f*u*u-63.f*v0*v0);
        float breaks=.31f*dry+.073f*sat((moisture-.53f)*5.f);
        condensate=sat(condensate-5.6f*breaks);
        extinction=.032f*condensate*profile*gap;
        float cirrus=filament(uv,-.246f,-.349f,.47f,.76f)+.68f*filament(uv,.448f,-.353f,-.72f,.64f);
        extinction+=veil*.00049f*cirrus;
    }
    dst[i]=make_float4(extinction,0,0,0);
}
__device__ float4 cloudAt(unsigned long long field,float3 q){
    return tex3D<float4>(field,q.x,q.z,q.y);
}
__device__ float3 cloudStep(float3 d,float m,float span){
    return make_float3(d.x*m/span,d.y*m/thickness,d.z*m/span);
}
__global__ void directCloud(float4* dst,int n,int h,unsigned long long field,float span){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n*n*h)return;
    float3 p=coord(i,n,h);
    if(dst[i].x==0.f)return;
    float3 step=cloudStep(sun(),16.f,span);
    float tau=0.f, up=0.f;
    for(float3 q=add(p,mul(step,.5f));q.y<1.f;q=add(q,step)){
        tau+=cloudAt(field,q).x*16.f;
    }
    for(float y=p.y+8.f/thickness;y<1.f;y+=16.f/thickness)
        up+=cloudAt(field,make_float3(p.x,y,p.z)).x*16.f;
    dst[i].y=__expf(-tau);
    dst[i].w=.25f+.61f*__expf(-.55f*up);
}
// Lambda iteration for diffuse transport. Integrate incoming radiance from
// neighboring voxels along 14 ordinate directions, applying Beer attenuation.
// The direct lobe remains anisotropic in sky(); subsequent orders isotropize.
__global__ void scatterCloud(float4* dst,int n,int h,unsigned long long field,float span){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n*n*h || dst[i].x==0.f)return;
    float3 p=coord(i,n,h);
    float J=0.f,D=0.f;
    for(int j=0;j<14;++j){
        float3 d;
        if(j<6){
            float a=(j&1)?1.f:-1.f;
            d=make_float3(j<2?a:0,j>=2 && j<4?a:0,j>=4?a:0);
        }else{
            int k=j-6;
            d=mul(make_float3((k&1)?1.f:-1.f,(k&2)?1.f:-1.f,(k&4)?1.f:-1.f),.57735027f);
        }
        float L=0,sky=0,T=1.f;
        float3 q=p;
        for(float ds=12.f;ds<120.f;ds*=1.32f){
            float3 st=cloudStep(d,ds,span);
            float4 v0=cloudAt(field,add(q,mul(st,.5f)));
            float tr=__expf(-ds*v0.x);
            L+=T*(1.f-tr)*(.25f*v0.y+v0.z);
            sky+=T*(1.f-tr)*v0.w;
            T*=tr; q=add(q,st);
        }
        J+=L;D+=sky+T*(d.y>0?.83f:(d.y<0?.24f:.48f));
    }
    dst[i].z=.997f*J/14.f;
    dst[i].w=.997f*D/14.f;
}
__global__ void projectCloud(float* dst,int n,float base,unsigned long long field){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n*n)return;
    float3 p=make_float3(((i%n)+.5f)/n,0.f,((i/n)+.5f)/n);
    float tau=0.f;
    for(float dh=8.f;dh<thickness;dh+=16.f){
        float3 q=add(p,cloudStep(sun(),(base+dh)/sun().y,layerSpan(base)));
        q.y=dh/thickness;
        tau+=cloudAt(field,q).x*16.f/sun().y;
    }
    dst[i]=__expf(-tau);
}
}
