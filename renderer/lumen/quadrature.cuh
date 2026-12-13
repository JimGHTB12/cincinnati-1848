#pragma once
// Sample the moving 3-D cloud solution into an equal-angle quadrature of
// the upper hemisphere. Atmospheric path integrals for visible sky are
// always evaluated directly. The quadrature is for indirect light.
#include "../../modules/atmosphere_sim/atmosphere.cuh"
constexpr int UCOUNT=1536,VCOUNT=384;
__global__ void project_sky(float4 *img,const void* field,V eye){
 int col=blockIdx.x*16+threadIdx.x,row=blockIdx.y*16+threadIdx.y;
 if(col>=UCOUNT||row>=VCOUNT)return;
 float lon=tau*(col+.5f)/UCOUNT,el=(.5f*pi)*(row+.5f)/VCOUNT;
 float3 direction=make_float3(cosf(lon)*cosf(el),sinf(el),sinf(lon)*cosf(el));
 V point(eye.x,eye.z,-eye.y);
 V c=atm1848::sky(field,point,direction);
 auto a=(const atm1848::Scene*)field;
 V residual=c-V(atm1848::clearSky(a,direction));
 img[row*UCOUNT+col]=make_float4(residual.x,residual.y,residual.z,direction.y);
 img[(row+VCOUNT)*UCOUNT+col]=make_float4(c.x,c.y,c.z,cosf(el)*sinf(el));
}
__global__ void zenith_flux(const float4*buffer,V *q){
 const int row=blockIdx.x;
 int tid=threadIdx.x;
 __shared__ V chroma[256];
 V c=0;
 for(int i=tid;i<UCOUNT;i+=256){
   float4 a=buffer[(row+VCOUNT)*UCOUNT+i];
   c+=V(a.x,a.y,a.z)*a.w;
 }
 chroma[tid]=c;__syncthreads();
 for(int i=128;i;i>>=1){
   if(tid<i)chroma[tid]+=chroma[tid+i];
   __syncthreads();
 }
 if(tid==0)q[row]=chroma[0]*(pi/(VCOUNT*UCOUNT));
}
Tex cloudsIndirect;
Buffer fluxGPU,skyGPU;
V incident;
extern "C" void radiometry(V *value){*value=incident;}
void quadrature(Scene&s){
 s.skyLight=V(.157,.222,.313);s.cloudIntegral=0;
 if(!s.atmo)return;
 if(!cloudsIndirect.id){
   // Use periodic azimuth, clamp elevation explicitly before lookup.
   cloudsIndirect.init<float4>(UCOUNT,VCOUNT,0,true);
   skyGPU.reserve(2*UCOUNT*VCOUNT*sizeof(float4));
   fluxGPU.reserve(VCOUNT*sizeof(V));
 }
 s.cloudIntegral=cloudsIndirect.id;
 s.skyOrigin=mix(s.a.eye,s.b.eye,.5f);
 project_sky<<<dim3(UCOUNT/16,VCOUNT/16),dim3(16,16)>>>((float4*)skyGPU.d,s.atmo,s.skyOrigin);
 zenith_flux<<<VCOUNT,256>>>((float4*)skyGPU.d,(V*)fluxGPU.d);
 CU(cudaMemcpy2DToArrayAsync(cloudsIndirect.a,0,0,(void*)skyGPU.d,UCOUNT*16,UCOUNT*16,VCOUNT,cudaMemcpyDeviceToDevice));
 V sums[VCOUNT];CU(cudaMemcpy(sums,(void*)fluxGPU.d,VCOUNT*sizeof(V),cudaMemcpyDeviceToHost));
 s.skyLight=0;for(V c:sums)s.skyLight+=c;
 incident=s.skyLight+V(1.43,1.227,.971)*s.sun.z;
}
