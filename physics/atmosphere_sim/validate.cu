// Standalone internal test TU. No exported debug state in the public API.
#include "atmosphere.cu"
#include <cstdio>
using namespace atm1848;

__global__ void residual(Domain d,const float4* u,const float* rhs,float4* stats){
    Cell c(d); int i=c.i;
    if(c.edge(d)){stats[i]=make_float4(0,0,0,0);return;}
    float3 vel=xyz(u[i]);
    float div=((vel.x-u[i-1].x)+(vel.y-u[i-c.Y].y)+(vel.z-u[i-c.Z].z))/d.h;
    float pre=rhs[i]/d.h;
    stats[i]=make_float4(pre*pre,div*div,dot3(vel,vel),fabsf(div));
}
__global__ void probe(const Scene* s,float4* res){
    int i=threadIdx.x;
    float3 o=make_float3(52,17,32);
    float3 d=make_float3((float(i%16)-7.5f)*.10f,(float(i/16)-3.f)*.05f,-1.f);
    d=mul(d,rsqrtf(dot3(d,d)));
    float3 c=make_float3(.28f,.42f,.7f),T;
    float3 dst=composite(s,o,d,200,c,.41f);
    float3 emission=transport(s,o,d,200,.41f,T);
    float3 err=sub(dst,add(emission,rgb(T,c)));
    float3 front=composite(s,o,d,1.5f,c,.1f);
    float3 diff=sub(front,air(s,o,d,1.5f,c));
    res[i]=make_float4(dot3(err,err),dot3(diff,diff),fminf(T.x,fminf(T.y,T.z)),fmaxf(T.x,fmaxf(T.y,T.z)));
}
int main(int argc,char** argv){
    setenv("ATM_PROFILE","study",1);
    int quality=argc>1?atoi(argv[1]):1;
    World w(".",quality);
    const double max_ratio=quality==0 ? .05:.001;
    for(double t:{0.,1.,3.,6.}){
        w.sample(t);
        int id=0;
        for(auto& plume:w.regions){
            auto& p=*plume;
            residual<<<p.n/256,256>>>(p.d,p.u.p,p.rhs.p,p.w.p);
            std::vector<float4> v(p.n);
            check(cudaMemcpy(v.data(),p.w.p,p.n*sizeof(float4),cudaMemcpyDeviceToHost));
            double pre=0,post=0;float maxspeed=0,peak=0;
            for(auto a:v){
                pre+=a.x; post+=a.y; maxspeed=std::max(maxspeed,a.z);peak=std::max(peak,a.w);
            }
            printf("t=%.3f region=%d rms_div_s-1=%.7f -> %.7f ratio=%.4f peak_s-1=%.4f max_speed_m_s=%.2f\n",
                   t,id++,sqrt(pre/p.n),sqrt(post/p.n),sqrt(post/pre),peak,sqrt(maxspeed));
            if(!(std::isfinite(pre) && std::isfinite(post) && post<pre*max_ratio*max_ratio
                 && maxspeed<400 && peak<1.f))return 1;
        }
        Buffer<float4> a(256);
        probe<<<1,256>>>(w.state.p,a.p);
        float4 v[256];check(cudaMemcpy(v,a.p,sizeof(v),cudaMemcpyDeviceToHost));
        for(auto e:v)if(!(e.x<1.e-10f && e.y<1.e-10f && e.z>=0 && e.w<=1))return 2;
    }
    puts("Finite projection, transmission bounds, transport equivalence and foreground occlusion passed.");
}
