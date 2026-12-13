#pragma once
namespace atm1848 {
// Lower bound on distance to a wet voxel using periodic atmospheric
// bins. Store negative clearance only in vacant cells, beyond interpolation
// support. This leaves all lit voxels and the public descriptor unchanged.
__device__ unsigned binIndex(int i,int n,int h){
    int x=(i%n)*32/n, z=(i/n%n)*32/n, y=(i/n/n)*8/h;
    return x+32*z+1024*y;
}
__global__ void markWet(const float4* field,int n,int h,unsigned* bins){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(field[i].x>0.f)atomicOr(bins+binIndex(i,n,h),1u);
}
__global__ void clearanceBins(const unsigned* bins,float* clearance,int n,int h,float span){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    int x=i%32,z=i/32%32,y=i/1024;
    // An ice-domain horizontal bin measures 768 m, a liquid cloud
    // bin 384 m. Use the true aspect ratio to bound the admissible skip.
    int ratio=span>period?36:9;
    int best=32768;
    for(int j=0;j<8192;j++)if(bins[j]){
        int dx=abs(x-j%32),dz=abs(z-j/32%32),dy=abs(y-j/1024);
        dx=max(0,min(dx,32-dx)-1);
        dz=max(0,min(dz,32-dz)-1);
        dy=max(0,dy-1);
        best=min(best,ratio*(dx*dx+dz*dz)+dy*dy);
    }
    float margin=2.f*sqrtf(2.f*(span/n)*(span/n)+(thickness/h)*(thickness/h));
    // 8 percent slack for vertical wind shear and rounding of texture coordinates.
    clearance[i]=fmaxf(0.f,.92f*(128.f*sqrtf(float(best))-margin));
}
__global__ void packClearance(float4* field,int n,int h,const float* clearance){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(field[i].x==0.f)field[i].w=-clearance[binIndex(i,n,h)];
}
}
