#include "river_host.h"
#include "river.cuh"
#include <cufft.h>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>
#include <string>
#include <algorithm>
#include <memory>

namespace ohio {
constexpr float dt=1.f/60.f, g=9.81f;
constexpr int modes=BANDS*TILE;
void check(cudaError_t result){if(result!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(result));}
void fftcheck(cufftResult result){if(result!=CUFFT_SUCCESS)throw std::runtime_error("cuFFT status "+std::to_string(result));}
template<class T> struct Buffer {
    T *p=nullptr;
    Buffer()=default;
    Buffer(const Buffer&)=delete;
    void allocate(size_t n){check(cudaMalloc(&p,n*sizeof(T)));}
    ~Buffer(){if(p)cudaFree(p);}
    void upload(const T* h,size_t n){check(cudaMemcpy(p,h,n*sizeof(T),cudaMemcpyHostToDevice));}
};
struct FFT {
    cufftHandle plan=0;
    ~FFT(){if(plan)cufftDestroy(plan);}
};
struct Patch {
    int w,h;
    float x0,z0,dx;
    float *depth;
    float4 *state,*next;
    float *silt,*nextSilt;
    bool surveyed;
};
struct Domain{
    Patch p{};
    Buffer<float> d,s;
    Buffer<float4> q;
    void init(std::ifstream& f){
        f.read((char*)&p,20);
        if(p.w<=0||p.w>8192||p.h<=0||p.h>1536||p.dx<.12f)throw std::runtime_error("invalid patch");
        int n=p.w*p.h;
        std::vector<float> dep(n);f.read((char*)dep.data(),n*4);
        d.allocate(n);d.upload(dep.data(),n);q.allocate(2*n);s.allocate(2*n);
        p.depth=d.p;p.state=q.p;p.next=q.p+n;p.silt=s.p;p.nextSilt=s.p+n;
    }
};
__device__ float envelope(int i,int j,Patch p){
    int d=min(min(i,p.w-1-i),min(j,p.h-1-j));
    return fade(d*p.dx/5.f);
}
__device__ float fluxDepth(float a,float b){return a>0&&b>0?.5f*(a+b):0.f;}
__device__ float upwind(float a,float l,float r,float u){
    return fmaxf(0.f,u)*(a-l)+fminf(0.f,u)*(r-a);
}
__device__ float current(float h,bool surveyed){return -.62f*sqrtf(sat(surveyed?h/1.88f:h*.31f));}
__global__ void reset(Patch p){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=p.w*p.h)return;
    p.state[k]=make_float4(0,0,0,0);p.silt[k]=0;
}
// C grid: (eta,U_east,V_south,foam). Momentum updates on wet faces only.
__global__ void momentum(Patch p,float t,bool active,float3 wheel,const float4* feet,const float4* bow,const float4* line){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=p.w*p.h)return;
    int i=k%p.w,j=k/p.w;
    float h=p.depth[k];
    float4 a=p.state[k];
    float u0=current(h,p.surveyed);
    if(i==0||j==0||i==p.w-1||j==p.h-1||h<=0){
        p.next[k]=make_float4(0,u0,0,0);p.nextSilt[k]=0;return;
    }
    float4 l=p.state[k-1],r=p.state[k+1],n=p.state[k-p.w],s=p.state[k+p.w];
    float u=.5f*(a.y+l.y),v=.5f*(a.z+n.z);
    float d=dt/p.dx;
    float relax=dt*(.055f+.017f/(.3f+h));
    float U=a.y-g*d*(r.x-a.x)-d*(upwind(a.y,l.y,r.y,u)+upwind(a.y,n.y,s.y,v))
                +relax*(u0-a.y);
    float V=a.z-g*d*(s.x-a.x)-d*(upwind(a.z,l.z,r.z,u)+upwind(a.z,n.z,s.z,v))
                -relax*a.z;
    float X=p.x0+i*p.dx,Z=p.z0+j*p.dx;
    float stir=0,impulse=0,air=0;
    // A separate diagnostic run can turn both wheels of Embassy under load.
    if(active && fabsf(X-wheel.x)<5.f && fabsf(fabsf(Z-wheel.y)-wheel.z)<2.6f){
        // 18 radial floats, 3.6 blade entries/s. Only immersed blades load water.
        float phase=t*3.6f-floorf(t*3.6f);
        float z=fabsf(Z-wheel.y)-wheel.z;
        for(int j=-2;j<=2;++j){
            float theta=(j-.27f-phase)*6.283185307f/18.f;
            float draft=4.092f*cosf(theta)-3.76f-.119f*sinf(theta);
            if(draft<=0)continue;
            float radius=4.092f-.5f*fminf(.548f,draft/fmaxf(.01f,cosf(theta)));
            float x=X-wheel.x-radius*sinf(theta)-.119f*cosf(theta);
            float a0=expf(-x*x*5.f-z*z*1.2f)*sat(draft/.33f);
            stir+=3.6f*a0;
            U-=dt*3.4f*a0;
            V+=dt*1.32f*a0*z*copysignf(1.f,Z-wheel.y);
            impulse-=.12f*x*a0;
        }
    }
    // An alternating pair of small shear layers leaves each stationary blade
    // tip. Momentum is injected antisymmetrically, then advected by the solve.
    if(!active && fabsf(X-wheel.x)<4.f && fabsf(fabsf(Z-wheel.y)-wheel.z)<2.55f){
        for(int c=0;c<2;++c){
            float x=X-wheel.x-(c==0?-.236f:1.102f);
            float z=fabsf(Z-wheel.y)-wheel.z;
            float side=copysignf(1.f,z)*copysignf(1.f,Z-wheel.y);
            float edge=fabsf(z)-1.14f;
            float envelope=expf(-2.1f*(x+.54f)*(x+.54f)-5.9f*edge*edge);
            float shed=sinf(2.45f*t+3.68f*x+2.18f*c+side);
            U-=dt*(.26f+.19f*shed)*envelope;
            V+=dt*.37f*side*envelope*shed;
            stir+=.073f*envelope*fmaxf(shed,0.f);
        }
    }
    if(bow && fabsf(X-bow->x)<8.2f && fabsf(Z-bow->y)<4.f){
        Skiff b=skiffPosition(*bow,bow[3601],X,Z);
        const float x=b.longitudinal,z=b.transverse;
        if(fabsf(x)<3.5f&&fabsf(z)<2.f){
            float gain=fade((t-13.f)/2.f)*fade((27.f-t)/2.f);
            // Gaussian transverse waterplane with a rounded hull taper.
            float q=x*.418f;
            float shape=expf(-q*q*q*q-2.46f*z*z);
            float pressure=.022f*gain*shape*b.speed*b.speed*sat(b.immersion*4.f);
            float forward=1.672f*q*q*q,lateral=4.92f*z;
            U+=g*dt*pressure*(b.fx*forward+b.fz*lateral);
            V+=g*dt*pressure*(b.fz*forward-b.fx*lateral);
            stir+=gain*.085f*b.speed*b.speed*expf(-(x-2.3f)*(x-2.3f)*3.f-z*z*5.f);
        }
    }
    // Subcell line drag and volume displacement are splatted to the C
    // grid as conservative source/sink pairs around the actual wet length.
    if(line&&fabsf(X-line[0].y)<7.f&&fabsf(Z-line[0].z)<6.f&&t>=line[0].x){
        float age=t-line[0].x;
        float x=X-line[0].y,z=Z-line[0].z;
        float q=(x*x+z*z)/.041f;
        float entry=expf(-.5f*q-13.f*age)*(1.f-expf(-.19f*line[0].w));
        impulse+=.24f*entry*(q-2.f);
        U+=dt*4.83f*x*entry;V+=dt*4.83f*z*entry;
        // A light rope entrains a short-lived bubble train. Distinguish
        // its air from sediment picked up at the bed several metres down.
        air+=.34f*entry;
        if(line[2].w>0.f){
            #pragma unroll 1
            for(int i=0;i<4;++i){
                float4 point=line[4+i],vel=line[8+i];
                float x=X-point.x,z=Z-point.z;
                float e=(x*x+z*z)/.0256f;
                if(e>12.f)continue;
                float wet=sat(vel.w/(2.f*line[1].z));
                float du=vel.x-u,dv=vel.z-v;
                float speed=fminf(3.f,sqrtf(du*du+dv*dv+vel.y*vel.y));
                // Drag coefficient for a crossflow cylinder with a small
                // surface mixing depth. Limit the impulse on an unresolved face.
                float drag=.621f*2.f*line[1].z*point.w*wet*expf(-.5f*e)*speed/(.16085f*.22f);
                float gain=fminf(.18f,dt*drag);
                U+=gain*du;V+=gain*dv;
                impulse+=.049f*drag*sat(-vel.y)* (e-2.f);
                air+=.071f*drag*speed*sat(-vel.y+.13f);
            }
        }
    }
    if(feet){
        for(int c=0;c<6;++c){
            float4 foot=feet[c],prev=feet[c-6];
            float x=X-foot.x,z=Z-foot.z;
            if(x*x+z*z>1.f||foot.y>.055f)continue;
            float vx=(foot.x-prev.x)/dt,vz=(foot.z-prev.z)/dt;
            float rad=c<4?.12f:.21f;
            float l2=(x*x+z*z)/(rad*rad),a0=expf(-.5f*l2)*sat((.055f-foot.y)*15.f);
            float strength=fminf(2.f,fabsf(foot.w)+.21f*hypotf(vx,vz));
            U+=dt*a0*(1.4f*vx+4.f*strength*x/rad);
            V+=dt*a0*(1.4f*vz+4.f*strength*z/rad);
            impulse+=.18f*a0*strength*(l2-2.f);stir+=1.6f*strength*a0;
        }
    }
    float env=envelope(i,j,p);
    float sponge=.13f*(1-env);
    U=mixf(U,u0,sponge);V*=1-sponge;
    if(p.depth[k+1]<=0)U=0;
    if(p.depth[k+p.w]<=0)V=0;
    float curl=.5f*((r.z-l.z)-(s.y-n.y))/p.dx;
    // Quiescent shear alone does not entrain a white sheet at a wall.
    float shear=fmaxf(0.f,fabsf(curl)-.55f);
    float breaking=sat(4.f*(fabsf(u-u0)+fabsf(v)-.08f));
    float flicker=.5f+.5f*sinf(5.3f*X+3.72f*t+2.2f*sinf(8.1f*Z+1.91f*t));
    shear*=breaking*(.32f+.68f*flicker);
    float foam=a.w-d*(upwind(a.w,l.w,r.w,u)+upwind(a.w,n.w,s.w,v))
              +dt*(.042f*shear*shear+stir+air-.53f*a.w);
    const float* b=p.silt+k;
    float sediment=*b-d*(upwind(*b,b[-1],b[1],u)+upwind(*b,b[-p.w],b[p.w],v))
                   +dt*(.13f*shear*expf(-h)+stir*.7f-.071f*(*b));
    p.nextSilt[k]=fminf(2.5f,fmaxf(0.f,sediment));
    p.next[k]=make_float4(a.x+dt*impulse,U,V,sat(foam));
}
__global__ void continuity(Patch p){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=p.w*p.h)return;
    int i=k%p.w,j=k/p.w;
    float h=p.depth[k];
    if(i==0||j==0||i==p.w-1||j==p.h-1||h<=0)return;
    // Only read the newly computed velocity members while updating eta in place.
    const float *d=p.depth+k;
    float div=fluxDepth(h,d[1])*p.next[k].y-fluxDepth(h,d[-1])*p.next[k-1].y+
              fluxDepth(h,d[p.w])*p.next[k].z-fluxDepth(h,d[-p.w])*p.next[k-p.w].z;
    // Balance the prescribed background flux on the curved reach. A solid
    // wall still intercepts that flux and creates a pressure perturbation.
    auto base=[&](float hn){return hn<0?fminf(-hn,h)*current(h,p.surveyed):fluxDepth(h,hn)*current(.5f*(h+hn),p.surveyed);};
    div-=base(d[1])-base(d[-1]);
    float drag=.0045f+.18f*(1-envelope(i,j,p));
    p.next[k].x=(p.next[k].x-(dt/p.dx)*div)*(1-drag);
}
__global__ void wetHistory(Patch p,float4* band,float t,bool start){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=p.w*p.h)return;
    float4 edge=band[k];
    if(fabsf(edge.x)>1.98f)return;
    int i=k%p.w,j=k/p.w;
    float x=p.x0+i*p.dx,z=p.z0+j*p.dx;
    float nx=edge.y,nz=edge.z;
    int r=max(0,min(p.w-1,i+__float2int_rn(nx*(.43f-edge.x)/p.dx)));
    int s=max(0,min(p.h-1,j+__float2int_rn(nz*(.43f-edge.x)/p.dx)));
    float4 near=p.state[s*p.w+r];
    // Persistent splash envelope sampled on the water side of immersed timbers.
    // Residual short crests have the same dispersion as the gravity spectrum.
    float run=.008f*sinf(2.8f*x-1.45f*z-3.82f*t)+.005f*sinf(2.31f*z+4.2f*t)
             +.003f*sinf(8.59f*z+5.6f*x-6.38f*t);
    float crest=near.x+run+.043f*near.w;
    band[k].w=start?0.f:fmaxf(crest,edge.w-.1f*(.0016f+.018f*fmaxf(0.f,edge.w)));
}
__global__ void evolve(const float4 *amp,float2 *out,float time){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    float4 c=amp[k];
    float a,b;
    sincosf(-time*c.z,&a,&b);
    float2 z=make_float2(c.x*b-c.y*a,c.x*a+c.y*b);
    out[k]=z;
    int i=k%N,j=(k/N)%N;
    float w=6.283185307f/period(k/TILE);
    float kx=w*(i<N/2?i:i-N),kz=w*(j<N/2?j:j-N);
    out[k+modes]=make_float2(-kx*z.y,kx*z.x);
    out[k+2*modes]=make_float2(-kz*z.y,kz*z.x);
}
__global__ void pack(const float2 *z,float4 *out,float3 wheel,bool active,const float* stamps,const float* feet,const float* skiff,const float* line,const float* nextLine,float blendLine,float2 eastOrigin){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    out[k]=make_float4(z[k].x,z[k+modes].x,z[k+2*modes].x,z[k].y);
    if(k>=8&&k<40)out[k].w=stamps[k-8];
    if(k>=40&&k<64)out[k].w=feet[k-40];
    if(skiff&&k>=64&&k<68)out[k].w=skiff[k-64];
    if(skiff&&k>=68&&k<72)out[k].w=skiff[3601*4+k-68];
    if(line&&k>=72&&k<152){
        float v=line[k-72];
        if(nextLine&&((k>=120&&k<136&&nextLine[10]==line[10])||k>=140))
            v=mixf(v,nextLine[k-72],blendLine);
        out[k].w=v;
    }
    if(k==5)out[5].w=line?1851.f:0.f;
    if(k==152)out[152].w=eastOrigin.x<450.f?1852.f:0.f;
    if(k==6)out[6].w=eastOrigin.x;
    if(k==7)out[7].w=eastOrigin.y;
    if(k==3)out[3].w=1848.f;
    if(k==4)out[4].w=skiff?1850.f:0.f;
    if(k==0)out[0].w=active?1.e6f:wheel.x;
    if(k==1)out[1].w=wheel.y+wheel.z;
    if(k==2)out[2].w=wheel.y-wheel.z;
}
#include "reach.cuh"
#include "swash.cuh"
__global__ void ocean(float4 *grid,float t,reach::State reachState){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    int i=k%W,j=k/W;
    float4 b=grid[BANK+i];
    float x=-768.f+.25f*i,z=b.x-16.f+j/b.z;
    float d=fminf(z-b.x,b.y-z);
    float depth=fmaxf(0.f,fminf(reach::floorDepth(reachState,x,z),fminf(.345f*(z-b.x),.052f*(b.y-z))));
    float4 a=tile(grid+AREA,0,x,z);
    float wind=shelter(x,z,d,t);
    float4 flow=reach::sample(reachState,x,z);
    float blend=fade(d*.22f);
    float u=mixf(current(depth,reachState.floor!=nullptr),flow.y,blend);
    float v=blend*flow.z;
    float clay=mixf(.68f+.84f*expf(-depth),flow.w,blend);
    // Contract current is the calibration at the downtown cross-section.
    float downtown=(1.f-fade((fabsf(x)-45.f)/145.f))*fade(d/35.f);
    u=mixf(u,-.62f,downtown);
    v=mixf(v,-.029f,downtown);
    // Elevation response near shallow margins is capped by available column.
    float setup=blend*flow.x;
    // Keep derivatives consistent with bilinear interpolation of reach setup.
    float sx=(x+768.f)/reach::DX,sz=(z-reach::Z0)/reach::DX;
    int ix=max(0,min(reach::NX-2,int(sx))),iz=max(0,min(reach::NZ-2,int(sz)));
    const float4* e=reachState.q+ix+iz*reach::NX;
    float gx=mixf(e[1].x-e[0].x,e[reach::NX+1].x-e[reach::NX].x,sat(sz-iz));
    float gz=mixf(e[reach::NX].x-e[0].x,e[reach::NX+1].x-e[1].x,sat(sx-ix));
    grid[k]=make_float4(wind*a.x+setup,wind*a.y+gx*blend/reach::DX,wind*a.z+gz*blend/reach::DX,0.f);
    grid[HYDRO+k]=make_float4(u,v,depth,clay);
}
__global__ void overlay(float4 *grid,Patch p,int i0,int j0,int nx,int ny){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=nx*ny)return;
    int i=i0+k%nx,j=j0+k/nx;
    float4 b=grid[BANK+i];
    float x=-768.f+.25f*i,z=b.x-16.f+j/b.z;
    int r=__float2int_rn((x-p.x0)/p.dx),s=__float2int_rn((z-p.z0)/p.dx);
    if(r<1||s<1||r>=p.w-1||s>=p.h-1)return;
    int id=j*W+i,q=s*p.w+r;
    float4 a=p.state[q],h=grid[id],o=grid[HYDRO+id];
    if(p.depth[q]<=0){grid[HYDRO+id]=make_float4(0,0,o.z,o.w);return;}
    float env=envelope(r,s,p);
    // Blend the two landing solutions where their physical grids overlap.
    // Elevation and gradient add. Velocity relaxes to the east solution.
    if(grid[AREA+6].w<450.f&&p.dx>.2f){
        float east=fade((x-405.f)/32.f);
        env*=p.w==4800?1.f-east:east;
    }
    auto eta=[&](int l){return p.depth[l]>0?p.state[l].x:a.x;};
    float dx=.5f*(eta(q+1)-eta(q-1))/p.dx,dz=.5f*(eta(q+p.w)-eta(q-p.w))/p.dx;
    h.x+=env*a.x;h.y+=env*dx;h.z+=env*dz;h.w=sat(h.w+env*a.w);
    float ve=(grid[AREA+6].w<450.f&&p.w==4800)?envelope(r,s,p):env;
    o.x=mixf(o.x,.5f*(a.y+p.state[q-1].y),ve);
    o.y=mixf(o.y,.5f*(a.z+p.state[q-p.w].z),ve);
    o.w+=env*p.silt[q];
    grid[id]=h;grid[HYDRO+id]=o;
}
std::vector<float4> spectrum(){
    std::vector<float4> amplitudes(modes);
    std::mt19937 rng(18480924);
    std::normal_distribution<double> gauss;
    constexpr double rms[]={.0082,.00225,.000405,.000047};
    constexpr double band[]={.38,6.55,33.,164.,805.};
    for(int b=0;b<BANDS;++b){
        double sum=0;
        for(int j=0;j<N;++j)for(int i=0;i<N;++i){
            double dk=6.283185307179586/period(b);
            double x=dk*(i<N/2?i:i-N),z=dk*(j<N/2?j:j-N);
            double k=hypot(x,z);
            if(k<band[b]||k>=band[b+1])continue;
            // Phillips directional spectrum in k-space with JONSWAP peak enhancement.
            // The longer residual gravity field survives a lull. Short waves
            // respond to the world-contract wind relative to the moving river.
            // Newport Barracks 1848-09-24 register, row 24. Wind from north.
            // Contract v6 infers U10=0.85 m/s. The short wave forcing uses
            // 72% at the surface. Current Doppler shift remains distinct.
            double wx=.62,wz=.85*.72+.029;
            double dir=(x*wx+z*wz)/(k*hypot(wx,wz));
            double L=b<2?.69:(wx*wx+wz*wz)/g;
            double kp=b<2?3.68:1.23/L;
            double q=(sqrt(k/kp)-1)/(k<kp?.07:.09);
            double density=exp(-1./pow(k*L,2)-pow(.0019*k,2))/pow(k,4)
                           *(.12+.88*dir*dir)*(dir<0?(b<2?.42:.1):1.)*pow(3.3,exp(-.5*q*q));
            double freq=sqrt((g*k+7.25e-5*k*k*k)*tanh(4.7*k))-.62*x-.029*z;
            double a=gauss(rng)*sqrt(density),c=gauss(rng)*sqrt(density);
            sum+=.5*(a*a+c*c);
            amplitudes[b*TILE+j*N+i]=make_float4(a,c,freq,0);
        }
        for(int i=b*TILE;i<(b+1)*TILE;++i){
            amplitudes[i].x*=rms[b]/sqrt(sum);
            amplitudes[i].y*=rms[b]/sqrt(sum);
        }
    }
    return amplitudes;
}
struct Solver {
    Buffer<float4> grid,amp,foot,yawl,entries,cast;
    Buffer<float2> work;
    FFT fft;
    Domain landing,ky,east;
    reach::Solver reachFlow;
    swash::Solver wet;
    int tick=0;
    bool paddle=false, wake=true;
    float3 wheel{};
    double last=-1;
    Solver(std::string root,int mode):paddle(mode&1),wake(!(mode&2)){
        bool surveyed=mode&4;
        if(surveyed)root+="/survey";
        std::ifstream input(root+"/shore.bin",std::ios::binary);
        input.exceptions(std::ios::badbit|std::ios::failbit);
        char magic[8];input.read(magic,8);
        if(std::string(magic,8)!="OHIO1848")throw std::runtime_error("bad shore.bin");
        if(wake&&!paddle&&!(mode&8)){
            std::ifstream rope(root+"/cast.bin",std::ios::binary);
            if(rope){
                char tag[8];rope.read(tag,8);
                std::vector<float4> lines(4921*20);
                rope.read((char*)lines.data(),lines.size()*16);
                if(!rope||std::string(tag,8)!="OHLINE07")throw std::runtime_error("invalid cast.bin");
                // Project the first wetted span onto its mean horizontal
                // axis. Preserve the centreline archive and enrich its
                // two unused rows only in this solver's private copy.
                for(int k=0;k<4921;++k){
                    const auto* wet=lines.data()+20*k;
                    if(wet[2].x<.478f)continue;
                    float ux=wet[7].x-wet[4].x,uz=wet[7].z-wet[4].z;
                    float span=hypotf(ux,uz);
                    if(span<.01f)continue;
                    float4 axis=make_float4(wet[3].x,wet[3].z,ux/span,uz/span);
                    for(int j=0;j<4921;++j)lines[j*20+16]=axis;
                    break;
                }
                cast.allocate(lines.size());cast.upload(lines.data(),lines.size());
            }
        }
        grid.allocate(COUNT);
        std::vector<float4> banks(W);input.read((char*)banks.data(),W*16);
        check(cudaMemcpy(grid.p+BANK,banks.data(),W*16,cudaMemcpyHostToDevice));
        std::vector<float4> feet(3601*6);input.read((char*)feet.data(),feet.size()*16);
        foot.allocate(feet.size());foot.upload(feet.data(),feet.size());
        landing.init(input);ky.init(input);east.init(input);
        landing.p.surveyed=ky.p.surveyed=east.p.surveyed=surveyed;
        float3 centers[2];input.read((char*)centers,sizeof(centers));
        wheel=make_float3(centers[0].x,.5f*(centers[0].z+centers[1].z),.5f*fabsf(centers[1].z-centers[0].z));
        if(paddle){
            Patch p=landing.p;
            std::vector<float> mask(p.w*p.h);
            check(cudaMemcpy(mask.data(),p.depth,mask.size()*4,cudaMemcpyDeviceToHost));
            for(int j=0;j<p.h;++j)for(int i=0;i<p.w;++i){
                float z=p.z0+j*p.dx;
                auto& h=mask[j*p.w+i];
                if(fabsf(p.x0+i*p.dx-wheel.x)<2&&fabsf(fabsf(z-wheel.y)-wheel.z)<1.4f&&h==-.34f)
                    h=fminf(.345f*z,surveyed?1.99f:6.25f);
            }
            landing.d.upload(mask.data(),mask.size());
        }
        std::vector<float4> track(3601);input.read((char*)track.data(),track.size()*16);

        std::vector<float4> stamps(3601*8);input.read((char*)stamps.data(),stamps.size()*16);
        entries.allocate(stamps.size());entries.upload(stamps.data(),stamps.size());
        std::vector<float4> strips(COUNT-HULL);
        input.read((char*)strips.data(),strips.size()*16);
        check(cudaMemcpy(grid.p+HULL,strips.data(),strips.size()*16,cudaMemcpyHostToDevice));
        track.resize(2*3601,make_float4(0,0,0,2.91259f));
        // Older shore.bin files end before the tilt extension.
        if(input.peek()!=std::ifstream::traits_type::eof())input.read((char*)(track.data()+3601),3601*16);
        yawl.allocate(track.size());yawl.upload(track.data(),track.size());
        amp.allocate(modes);amp.upload(spectrum().data(),modes);
        work.allocate(modes*3);
        int size[2]={N,N};
        fftcheck(cufftPlanMany(&fft.plan,2,size,nullptr,1,TILE,nullptr,1,TILE,CUFFT_C2C,3*BANDS));
        reachFlow.allocate(input,surveyed,east.p.x0<450.f);
        if(east.p.x0<450.f)wet.init(input);
        if(!input.eof()&&input.peek()!=std::ifstream::traits_type::eof())
            throw std::runtime_error("unexpected trailing river input");
        if((reachFlow.state.floor!=nullptr)!=surveyed)throw std::runtime_error("incompatible bed input");
        rewind();
    }
    void rewind(){
        for(Patch *p:{&landing.p,&ky.p,&east.p})reset<<<(p->w*p->h+255)/256,256>>>(*p);
        reachFlow.reset(grid.p);
        wet.reset();
        wetHistory<<<(EAST-HULL)/256,256>>>(landing.p,grid.p+HULL,0,true);
        wetHistory<<<(COUNT-EAST)/256,256>>>(east.p,grid.p+EAST,0,true);
        tick=-3600;last=-1;
    }
    const float4* lineAt(int stamp)const{
        return cast.p&&stamp>=2280&&stamp<=7200?cast.p+(stamp-2280)*20:nullptr;
    }
    void step(Patch &p,const float4* contacts){
        int n=(p.w*p.h+255)/256;
        momentum<<<n,256>>>(p,dt*tick,paddle,wheel,contacts,
            (wake && &p==&landing.p&&tick>=780&&tick<=1620)?yawl.p+tick:nullptr,
            &p==&landing.p?lineAt(2*tick+1):nullptr);
        continuity<<<n,256>>>(p);
        std::swap(p.state,p.next);std::swap(p.silt,p.nextSilt);
    }
    const float4* sample(double seconds){
        if(!std::isfinite(seconds)||seconds<0||seconds>60)throw std::runtime_error("expected t in [0,60]");
        if(seconds==last)return grid.p;
        int goal=int(std::round(seconds*60.));
        if(goal<tick)rewind();
        while(tick<goal){
            if(tick%5==0)reachFlow.step();
            step(landing.p,nullptr);step(east.p,nullptr);
            step(ky.p,tick>=0?foot.p+6*(tick+1):nullptr);
            ++tick;
            if(tick%6==0){
                wetHistory<<<(EAST-HULL)/256,256>>>(landing.p,grid.p+HULL,tick*dt,false);
                wetHistory<<<(COUNT-EAST)/256,256>>>(east.p,grid.p+EAST,tick*dt,false);
            }
        }
        evolve<<<modes/256,256>>>(amp.p,work.p,seconds);
        fftcheck(cufftExecC2C(fft.plan,work.p,work.p,CUFFT_INVERSE));
        int knot=int(std::floor(seconds*120));
        pack<<<modes/256,256>>>(work.p,grid.p+AREA,wheel,paddle,(float*)(entries.p+tick*8),(float*)(foot.p+tick*6),wake?(float*)(yawl.p+tick):nullptr,
            (const float*)lineAt(knot),(const float*)lineAt(knot+1),float(seconds*120-knot),
            make_float2(east.p.x0,east.p.z0));
        wet.advanceTo(seconds);
        wet.output(grid.p);
        ocean<<<AREA/256,256>>>(grid.p,seconds,reachFlow.state);
        overlay<<<4800*576/256,256>>>(grid.p,landing.p,72,0,4800,576);
        overlay<<<1536*1088/256,256>>>(grid.p,east.p,int((east.p.x0+768.f)*4.f),0,1536,1088);
        overlay<<<128*256/256,256>>>(grid.p,ky.p,5248,1536,128,256);
        check(cudaGetLastError());
        last=seconds;
        return grid.p;
    }
};
}
namespace {
thread_local std::string lastError;
}
extern "C" const char* ohio_error(){return lastError.c_str();}
extern "C" void* ohio_create_mode(const char* root,int mode){
    try{return new ohio::Solver(root,mode);}
    catch(const std::exception &e){lastError=e.what();return nullptr;}
}
extern "C" void* ohio_create(const char* root){return ohio_create_mode(root,0);}
extern "C" void ohio_release(void* s){delete static_cast<ohio::Solver*>(s);}
extern "C" const float4* ohio_sample(void* s,double t){
    try{return static_cast<ohio::Solver*>(s)->sample(t);}
    catch(const std::exception &e){lastError=e.what();return nullptr;}
}
extern "C" const float4* ohio_hydro(void* s){return static_cast<ohio::Solver*>(s)->grid.p+ohio::HYDRO;}
