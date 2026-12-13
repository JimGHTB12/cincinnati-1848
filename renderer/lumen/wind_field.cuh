#pragma once
#include "../../modules/river_sim/river.cuh"
#include "wind_model.h"
#define RT_DEVICE __device__ __forceinline__
#include "fetch03.inl"
#undef RT_DEVICE
namespace airWater {
// Use the incoming velocity and depth at this actual stratum. Grid rows
// follow metres south of the northern bank, covering the entire survey.
__global__ void exchange(const float4* river,float time,Forces field,float4 *out){
    int i=blockIdx.x*blockDim.x+threadIdx.x,j=blockIdx.y*blockDim.y+threadIdx.y;
    if(i>=Width||j>=Height)return;
    float x=float(i)-768.f;
    float4 line=ohio::bank(river,x);
    float z=fminf(line.x+j,line.y);
    float4 q=ohio::hydro(river,x,z);
    float2 a=fetch03::exposure(river,x,z,time,q);
    float4 l=ohio::hydro(river,x-1,z),r=ohio::hydro(river,x+1,z);
    float4 n=ohio::hydro(river,x,z-1),s=ohio::hydro(river,x,z+1);
    float div=.5f*((r.x-l.x)+(s.y-n.y));
    out[i+Width*j]=solve(field,x,z,time,a,make_float2(q.x,q.y),div);
}
inline void update(Scene& camera){
    static Buffer storage;
    static const Forces modes=init();
    camera.wind_fetch=nullptr;
    if(!camera.river||camera.restoreSlopes<2)return;
    storage.reserve(Width*Height*sizeof(float4));
    float4* grid=(float4*)storage.d;
    exchange<<<dim3((Width+31)/32,(Height+7)/8),dim3(32,8)>>>(camera.river,camera.time,modes,grid);
    CU(cudaGetLastError());
    camera.wind_fetch=grid;
}
}
