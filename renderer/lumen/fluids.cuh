#pragma once
#include <cufft.h>
#include "common.h"
#define D __device__ inline
D float normalRand(U k){return sqrtf(-2*logf(fmaxf(1e-10f,rnd(k))))*cosf(tau*rnd(k+332));}
D float2 cmul(float2 a,float2 b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
constexpr int N=1024;
__global__ void spectrum(float2 *field,float L,float peak,float rms,float t,U seed){
 int i=blockIdx.x*blockDim.x+threadIdx.x,x=i%N,y=i/N;
 float dk=tau/L;V k=V(x<N/2?x:x-N,y<N/2?y:y-N,0)*dk;
 float K=fmaxf(len(k),1e-5f),kp=tau/peak;
 V wind=unit(V(.92,.49,0));
 // Linearized finite-depth gravity / capillary wave dispersion with flow
 float freq=sqrtf((9.81f*K+.000073f*K*K*K)*tanhf(5*K));
 float spread=dot(k,wind)/K;
 float ph=(freq-.62*k.x+.029*k.y)*t;
 float power=expf(-1.25f*sq(kp/K)-sq(K/(kp*16)))*sq(sq(kp/K))*(.08f+1.84f*sq(spread))*S(-.42,.52,spread);
 float amp=rms*dk/kp*sqrtf(power*.78f);
 float2 h=cmul({normalRand(i*3+seed)*amp,normalRand(i*3+seed+1)*amp},{cosf(ph),-sinf(ph)});
 field[i]=h;field[i+N*N]=cmul(h,{0,k.x});field[i+2*N*N]=cmul(h,{0,k.y});
}
__global__ void unpack(float2 *field,float4 *o){
 int i=blockIdx.x*blockDim.x+threadIdx.x;o[i]={field[i].x,field[i+N*N].x,field[i+N*N*2].x,field[i].y};
}
struct Tex{
 cudaArray_t a=nullptr;cudaTextureObject_t id=0;
 template<class T>void init(int w,int h,int z=0,bool wrap=true,bool norm=false){
 auto fmt=cudaCreateChannelDesc<T>();
 if(z)CU(cudaMalloc3DArray(&a,&fmt,make_cudaExtent(w,h,z)));else CU(cudaMallocArray(&a,&fmt,w,h));
 cudaResourceDesc r={};r.resType=cudaResourceTypeArray;r.res.array.array=a;cudaTextureDesc d={};
 for(int j=0;j<3;j++)d.addressMode[j]=wrap?cudaAddressModeWrap:cudaAddressModeClamp;
 d.filterMode=cudaFilterModeLinear;d.readMode=norm?cudaReadModeNormalizedFloat:cudaReadModeElementType;d.normalizedCoords=1;CU(cudaCreateTextureObject(&id,&r,&d,nullptr));}
};
Tex waves[3],noiseTex;
cufftHandle fft;
float2* fftdata;float4 *ww;
void initFluids(Scene &s){
 noiseTex.init<unsigned char>(128,128,128,true,true);vector<unsigned char> noise(128*128*128);for(int i=0;i<noise.size();i++)noise[i]=hash32(i)&255;
 cudaMemcpy3DParms p={};p.srcPtr=make_cudaPitchedPtr(noise.data(),128,128,128);p.dstArray=noiseTex.a;p.extent=make_cudaExtent(128,128,128);p.kind=cudaMemcpyHostToDevice;CU(cudaMemcpy3D(&p));s.noise=noiseTex.id;
 for(int j=0;j<3;j++){waves[j].init<float4>(N,N);s.wave[j]=waves[j].id;}
 int dim[2]={N,N};
 if(cufftPlanMany(&fft,2,dim,nullptr,1,N*N,nullptr,1,N*N,CUFFT_C2C,3))abort();
 CU(cudaMalloc(&fftdata,3*N*N*sizeof(float2)));CU(cudaMalloc(&ww,N*N*sizeof(float4)));
}
void waterStep(float time){
 float L[]={128,24,4},peak[]={7.7,1.13,.168},rms[]={.025,.0046,.00053};
 for(int j=0;j<3;j++){
 spectrum<<<N*N/256,256>>>(fftdata,L[j],peak[j],rms[j],time,3012041*j);
 if(cufftExecC2C(fft,fftdata,fftdata,CUFFT_INVERSE))abort();
 unpack<<<N*N/256,256>>>(fftdata,ww);
 CU(cudaMemcpy2DToArray(waves[j].a,0,0,ww,N*16,N*16,N,cudaMemcpyDeviceToDevice));}
}
