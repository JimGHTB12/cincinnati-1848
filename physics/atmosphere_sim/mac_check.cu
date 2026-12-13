// Verify the exact production staggered operators on a manufactured field.
#include "atmosphere.cu"
#include <cstdio>
using namespace atm1848;

__device__ float3 velocity(float3 p,int mode){
    float x=p.x,y=p.y,z=p.z;
    if(!mode)return make_float3(.43f*x+.79f*y-.35f*z+.21f,-.82f*x-.21f*y+.35f*z+.09f,
                              .17f*x-.52f*y-.22f*z-.13f);
    return make_float3(sinf(x)*cosf(y)*cosf(z),-cosf(x)*sinf(y)*cosf(z),0.f);
}
__device__ float3 solutionCurl(float3 p,int mode){
    if(!mode)return make_float3(-.87f,-.52f,-1.61f);
    return make_float3(-cosf(p.x)*sinf(p.y)*sinf(p.z),-sinf(p.x)*cosf(p.y)*sinf(p.z),
                        2.f*sinf(p.x)*sinf(p.y)*cosf(p.z));
}
__device__ float3 face(int axis,float h){
    return make_float3(axis==0?h*.5f:0,axis==1?h*.5f:0,axis==2?h*.5f:0);
}
__device__ float3 worldPt(Cell c,Domain d){
    return sub(mul(c.point(),d.h),v(3.14159265f));
}
__global__ void initExact(Domain d,float4* u,int mode){
    Cell c(d);float3 p=worldPt(c,d);
    u[c.i]=make_float4(velocity(add(p,face(0,d.h)),mode).x,velocity(add(p,face(1,d.h)),mode).y,
                       velocity(add(p,face(2,d.h)),mode).z,0);
}
__device__ float maximum(float3 a){
    return fmaxf(fabsf(a.x),fmaxf(fabsf(a.y),fabsf(a.z)));
}
__global__ void residuals(Domain d,const float4* u,float4* test,int mode){
    Cell c(d); int i=c.i;
    if(c.x<3||c.x>=d.nx-3||c.y<3||c.y>=d.ny-3||c.z<3||c.z>=d.nz-3){
        test[i]=make_float4(0,0,0,0);return;
    }
    float3 p=worldPt(c,d);
    float err=0.f, aerr=0.f, base=0.f;
    // Use a small fixed dt so all traced points remain inside the test volume.
    float dt=.0125f;
    for(int j=0;j<3;++j){
        float3 q=add(p,face(j,d.h)),w=velocity(q,mode);
        float3 a=faceVelocity(c,u,j);
        err=fmaxf(err,maximum(sub(a,w)));
        base=fmaxf(base,maximum(sub(centerVel(c,u),w)));
        float3 expected=velocity(sub(q,mul(w,dt)),mode);
        float sol=j==0?expected.x:(j==1?expected.y:expected.z);
        float pred=j==0?advectFace<0>(d,c,u,dt/d.h):(j==1?advectFace<1>(d,c,u,dt/d.h):advectFace<2>(d,c,u,dt/d.h));
        aerr=fmaxf(aerr,fabsf(sol-pred));
    }
    float curlErr=maximum(sub(centeredCurl(c,u,1.f/d.h),solutionCurl(p,mode)));
    test[i]=make_float4(err,curlErr,aerr,base);
}
int main(){
    for(int m=0;m<2;++m){
        double preC=0,preV=0;
        for(int n:{32,64,128}){
            Domain d={};d.nx=d.ny=d.nz=n;d.h=6.283185307f/n;
            int count=n*n*n;
            Buffer<float4> u(count),out(count);
            initExact<<<count/256,256>>>(d,u.p,m);
            residuals<<<count/256,256>>>(d,u.p,out.p,m);
            std::vector<float4> data(count);
            check(cudaMemcpy(data.data(),out.p,count*sizeof(float4),cudaMemcpyDeviceToHost));
            float peakV=0,peakC=0,peakA=0,base=0;
            for(auto k:data){
                if(!(std::isfinite(k.x)&&std::isfinite(k.y)&&std::isfinite(k.z)&&std::isfinite(k.w)))return 3;
                peakV=fmaxf(peakV,k.x);peakC=fmaxf(peakC,k.y);peakA=fmaxf(peakA,k.z);base=fmaxf(base,k.w);
            }
            printf("%s %3d max |error|   transverse=%.9g curl=%.9g advected=%.9g collocated=%.9g\n",
                 m?"Taylor-Green":"affine",n,peakV,peakC,peakA,base);
            if(!m&&(peakV>4.e-6f||peakC>.00008f||peakA>5.e-6f))return 1;
            if(m && preC>0 && (peakC/preC>.31||peakV/preV>.31))return 2;
            preC=peakC;preV=peakV;
        }
    }
    puts("Staggered interpolation, advection and vorticity passed.");
}
