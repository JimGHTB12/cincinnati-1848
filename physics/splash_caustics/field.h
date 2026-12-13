#pragma once
#include <cuda_runtime.h>
namespace sc40 {
// Per shutter time. Half-open grid of SI height, dx, dz, foam.
struct Field {
    float4* data;
    float x,z,step;
    int size;
};
struct Ring {
    float x,z,age,radius,amplitude,depth,driftX,driftZ;
};
constexpr int hashSize=1<<21;
struct Photon {float3 p,n,flux;int next;};
struct State {
    Photon* photons;
    int* heads;
    Field field;
    int count;
    Ring rings[512];
};
cudaError_t sample(Field f,const float4* river,float t);
}
