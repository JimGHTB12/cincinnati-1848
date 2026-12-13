// Isolated pressure release, predicting residence time and integrated liquid mass.
#include "atmosphere.cu"
#include <cstdio>
using namespace atm1848;
__global__ void reduceMist(Domain d,const float4* a,float4* stats){
    Cell c(d);
    float4 f=a[c.i]; float3 p=mul(c.point(),d.h);
    __shared__ float4 s[256];
    int k=threadIdx.x;
    s[k]=make_float4(f.z,f.z,f.z*p.x,f.z*p.y);
    __syncthreads();
    for(int j=128;j;j/=2){
        if(k<j){
            float4 b=s[k+j];
            s[k].x=fmaxf(s[k].x,b.x);s[k].y+=b.y;s[k].z+=b.z;s[k].w+=b.w;
        }
        __syncthreads();
    }
    if(k==0)stats[blockIdx.x]=s[0];
}
int main(int argc,char**argv){
    int quality=argc>1?atoi(argv[1]):0;
    int vent=argc>2?atoi(argv[2]):4;
    std::ifstream input("day.txt");
    int idx;Outlet e{};
    Scene s={};s.windZ=1.f;
    Plume p;
    while(input>>idx>>e.center.x>>e.center.y>>e.center.z>>e.radius>>e.rate>>e.steam>>e.seed)
        if(int(e.steam)==vent){p.d.src[p.d.count++]=e;break;}
    if(p.d.count!=1)return 1;
    p.setup(s,quality);
    int first=vent==4?38:(vent==3?17:33);
    int hz=quality==2?48:24;
    p.start(first-3);
    Buffer<float4> out(p.n/256);
    std::vector<float4> data(p.n/256);
    puts("t_s,max_m-1,total_g,downwind_m,above_m");
    for(int step=(first-3)*hz+1;step<=(first+8)*hz;++step){
        float t=float(step)/hz;
        p.advance(1.f/hz,t);
        if(step<hz*first || step%(hz/4))continue;
        reduceMist<<<p.n/256,256>>>(p.d,p.a.p,out.p);
        check(cudaMemcpy(data.data(),out.p,data.size()*sizeof(float4),cudaMemcpyDeviceToHost));
        double peak=0,mass=0,dx=0,dy=0;
        for(auto q:data){
            peak=fmaxf(peak,q.x);
            mass+=q.y;dx+=q.z;dy+=q.w;
        }
        if(mass>0){dx=dx/mass-p.d.src[0].center.x;dy=dy/mass-p.d.src[0].center.y;}
        printf("%.3f,%.6f,%.6f,%.3f,%.3f\n",t,peak*.24,mass*1.22*pow(p.d.h,3),dx,dy);
    }
}
