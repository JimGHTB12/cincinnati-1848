#pragma once
namespace atm1848 {
// Nodal V-cycle for the pressure correction. The extra high-end coarse node
// covers an odd number of fine intervals; the fine shell stays p=0 throughout.
struct Shape{
    int x,y,z;
    __host__ __device__ int size()const{return x*y*z;}
    __device__ bool edge(int i,int j,int k)const{
        return i==0||j==0||k==0||i>=x-1||j>=y-1||k>=z-1;
    }
    __device__ int at(int i,int j,int k)const{return i+x*(j+y*k);}
    Shape coarser()const{return {x/2+1,y/2+1,z/2+1};}
};
__device__ __forceinline__ float sums(Shape g,const float* p,int i){
    int s=g.x*g.y;
    return p[i+1]+p[i-1]+p[i+g.x]+p[i-g.x]+p[i+s]+p[i-s];
}
__global__ void smoothRB(Shape g,float* p,const float* rhs,int parity,float omega){
    int n=blockIdx.x*blockDim.x+threadIdx.x;
    int width=(g.x+1)/2;
    int j=(n/width)%g.y, k=n/(width*g.y), i=2*(n%width)+((j+k+parity)&1);
    if(g.edge(i,j,k))return;
    int l=g.at(i,j,k);
    float f=(sums(g,p,l)-rhs[l])/6.f;
    p[l]+=omega*(f-p[l]);
}
__global__ void errorField(Shape g,const float* p,const float* rhs,float* res){
    int l=blockIdx.x*blockDim.x+threadIdx.x;
    if(l>=g.size())return;
    res[l]=g.edge(l%g.x,l/g.x%g.y,l/(g.x*g.y)) ? 0.f : rhs[l]+6.f*p[l]-sums(g,p,l);
}
__global__ void restrictError(Shape fine,Shape coarse,const float* res,float* p,float* rhs){
    int l=blockIdx.x*blockDim.x+threadIdx.x;
    if(l>=coarse.size())return;
    p[l]=0.f;
    int x=l%coarse.x,y=l/coarse.x%coarse.y,z=l/(coarse.x*coarse.y);
    if(coarse.edge(x,y,z)){rhs[l]=0.f;return;}
    int i=fine.at(2*x,2*y,2*z);
    float sum=0.f;
    #pragma unroll
    for(int k=-1;k<=1;k++){
        #pragma unroll
        for(int j=-1;j<=1;j++){
            int q=i+fine.x*(j+fine.y*k);
            sum+=((j?1.f:2.f)*(k?1.f:2.f))*(res[q-1]+2.f*res[q]+res[q+1]);
        }
    }
    rhs[l]=sum*(4.f/64.f); // full weighting, then (H/h)^2
}
__global__ void interpolateAdd(Shape fine,Shape coarse,float* p,const float* e){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=fine.size())return;
    int x=i%fine.x,y=i/fine.x%fine.y,z=i/(fine.x*fine.y);
    if(fine.edge(x,y,z))return;
    int j=coarse.at(x/2,y/2,z/2);
    int a=x&1,b=coarse.x*(y&1),c=coarse.x*coarse.y*(z&1);
    p[i]+=.125f*(e[j]+e[j+a]+e[j+b]+e[j+a+b]+e[j+c]+e[j+c+a]+e[j+c+b]+e[j+c+a+b]);
}
static void smooth(Shape g,float* p,float* rhs,int iters,float omega){
    int blocks=(((g.x+1)/2)*g.y*g.z+255)/256;
    for(int i=0;i<2*iters;i++)smoothRB<<<blocks,256>>>(g,p,rhs,i&1,omega);
}
static void vcycle(Shape g,float* p,float* rhs,float* scratch,int depth){
    if(!depth){
        smooth(g,p,rhs,14,1.46f);
        return;
    }
    Shape c=g.coarser();
    float* cp=scratch+g.size();
    float* cr=cp+c.size();
    int b=(g.size()+255)/256;
    smooth(g,p,rhs,2,1.1f);
    errorField<<<b,256>>>(g,p,rhs,scratch);
    restrictError<<<(c.size()+255)/256,256>>>(g,c,scratch,cp,cr);
    vcycle(c,cp,cr,cr+c.size(),depth-1);
    interpolateAdd<<<b,256>>>(g,c,p,cp);
    smooth(g,p,rhs,2,1.04f);
}
}
