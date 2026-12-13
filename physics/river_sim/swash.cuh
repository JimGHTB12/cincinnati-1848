// Finite-volume wetting and drying solver in the low-angle Kentucky shot.
// Include from river.cu inside namespace ohio or from swash_reference.cpp.
#pragma once
namespace swash {
constexpr int NX=512,NZ=256,SIZE=NX*NZ;
constexpr float X0=552.f,Z0=357.f,DX=.0625f,DT=1.f/120.f,GRAV=9.81f;
constexpr int LINES=32;
constexpr float DRY=.00009f;
#ifdef __CUDACC__
#define WS __host__ __device__ __forceinline__
#else
#define WS inline
#endif
struct Wave {float kx,kz,w,amp,phase,ux,uz;};
struct Site {float elevation,crossing;};
WS float clamp(float a){return fminf(1.f,fmaxf(a,0.f));}
WS float rise(float a){a=clamp(a);return a*a*(3.f-2.f*a);}
// Celerity is shared by all columns. The forcing starts well outside the
// capillary fringe. Use the same directional Phillips and peak factor as
// the body spectrum, with shallow-water dispersion at d=3.1 m from shore.
inline std::vector<Wave> spectrum(){
    std::vector<Wave> waves;
    std::mt19937 rng(18480924);
    std::uniform_real_distribution<float> unit(0,1);
    double sum=0;
    constexpr float depth=.1612f;
    for(int j=0;j<LINES;++j){
        float k=1.63f+4.73f*(j+unit(rng))/LINES;
        float angle=.335f+1.44f*(unit(rng)-.5f);
        float x=sinf(angle),z=cosf(angle);
        float dir=(.62f*x+.641f*z)/.8918f;
        float q=(sqrtf(k/3.68f)-1.f)/(k<3.68f?.07f:.09f);
        float density=(.12f+.88f*dir*dir)*expf(-1.f/(.69f*.69f*k*k))
               *powf(3.3f,expf(-.5f*q*q))/(k*k*k);
        float speed=sqrtf((GRAV*k+7.25e-5f*k*k*k)*tanhf(k*depth));
        float amp=sqrtf(density);
        waves.push_back({k*x,k*z,speed-.124f*k*x+.039f*k*z,amp,
                         unit(rng)*6.2831853f,x*k*GRAV/speed,z*k*GRAV/speed});
        sum+=.5*amp*amp;
    }
    for(auto& w:waves) w.amp*=.00425f/std::sqrt(sum);
    return waves;
}
WS float4 wind(float x,float z,float t,const Wave *s){
    float a=0,b=0,c=0;
    for(int i=0;i<LINES;++i){
        Wave w=s[i];
        float h=w.amp*cosf(w.kx*(x-561.f)+w.kz*(z-365.f)-w.w*t+w.phase);
        a+=h;b+=w.ux*h;c+=w.uz*h;
    }
    return make_float4(a,b-.123f,c+.039f,0.f);
}
// q=(h,u,v,b). Hydrostatic reconstruction in the outward normal frame,
// central-upwind flux, and the cell-side pressure correction. For a lake
// at rest both the normal transport and each corrected momentum flux vanish.
template<int SX,int SZ>
WS float3 flux(float4 a,float4 b){
    float bed=fmaxf(a.w,b.w);
    float ha=fmaxf(0.f,a.x+(a.w-bed)),hb=fmaxf(0.f,b.x+(b.w-bed));
    float va=SX*a.y+SZ*a.z,vb=SX*b.y+SZ*b.z;
    float ua=fabsf(va)+sqrtf(GRAV*ha),ub=fabsf(vb)+sqrtf(GRAV*hb);
    float speed=fmaxf(ua,ub);
    float l=.5f*ha*(va+speed),r=.5f*hb*(vb-speed);
    float p=.25f*GRAV*(hb-ha)*(hb+ha);
    return make_float3(l+r,l*a.y+r*b.y+SX*p,l*a.z+r*b.z+SZ*p);
}
WS float4 calm(float bed){return make_float4(fmaxf(-bed,0.f),0.f,0.f,bed);}
WS float4 advance(const float4* q,float offset,float4 wave){
    float4 a=q[0];
    float3 m=flux<-1,0>(a,q[-1]),n=flux<1,0>(a,q[1]);
    float3 u=flux<0,-1>(a,q[-NX]),v=flux<0,1>(a,q[NX]);
    constexpr float r=DT/DX;
    float h=fmaxf(0.f,a.x-r*((m.x+n.x)+(u.x+v.x)));
    float hu=a.x*a.y-r*((m.y+n.y)+(u.y+v.y));
    float hv=a.x*a.z-r*((m.z+n.z)+(u.z+v.z));
    // A narrow internal forcing band absorbs outgoing waves and drives
    // inward free-surface and discharge. Its width tapers before the shot.
    float weight=rise((offset-2.36f)*1.39f)*.132f;
    float goal=fmaxf(0.f,wave.x-a.w);
    h+=weight*(goal-h);
    hu+=weight*(goal*wave.y-hu);hv+=weight*(goal*wave.z-hv);
    if(h<=DRY)return make_float4(h,0,0,a.w);
    float inv=1.f/h;
    float ux=hu*inv,uz=hv*inv;
    // Manning friction becomes dominant on the millimetric film.
    float vel=sqrtf(ux*ux+uz*uz);
    float manning=GRAV*.023f*.023f;
    float h13=1.f/cbrtf(fmaxf(.0012f,h));
    float drag=1.f+DT*manning*vel*h13*inv;
    float mult=fminf(1.f/drag,.81f/(vel+.000001f));
    return make_float4(h,ux*mult,uz*mult,a.w);
}
#undef WS
#ifdef __CUDACC__
__global__ void force(float4 *src,const Wave* waves,const float* shore,float time){
    int i=threadIdx.x+blockDim.x*blockIdx.x;
    src[i]=wind(X0+i*DX,shore[i]-3.08f,time,waves);
}
__global__ void resetWet(float4* q,const float* bed){
    int k=threadIdx.x+blockDim.x*blockIdx.x;
    q[k]=calm(bed[k]);
}
__global__ void update(float4* next,const float4* q,const float* shore,const float4* src){
    int k=threadIdx.x+blockDim.x*blockIdx.x;
    int i=k%NX,j=k/NX;
    float distance=shore[i]-(Z0+j*DX);
    if(distance>3.65f||distance<-.91f||i==0||i==NX-1||j==0||j==NZ-1){
        next[k]=calm(q[k].w);return;
    }
    next[k]=advance(q+k,distance,src[i]);
}
// The fourth component of the three fine spectral tiles is auxiliary
// storage. This keeps both the CUDA pointer and all public offsets stable.
__global__ void damp(float2* history,const float4* q,bool start){
    int k=threadIdx.x+blockDim.x*blockIdx.x;
    float4 a=q[k];
    bool wet=a.x>.0005f;
    float2 last=start?make_float2(-.05f,60.f):history[k];
    float crest=last.x-.00054f/60.f;
    history[k]=make_float2(wet?fmaxf(a.x+a.w,crest):crest,wet?0.f:fminf(60.f,last.y+1.f/60.f));
}
__global__ void publish(float4* planes,const float4* q,const float2* history){
    int k=threadIdx.x+blockDim.x*blockIdx.x;
    int i=k%NX,j=k/NX;
    float4 a=q[k];
    // Extrapolate the free surface across the first dry cell. A rock
    // protruding from the water must not create an upward liquid spire.
    float center=a.x>DRY?a.x+a.w:fminf(.006f,fmaxf(-.006f,a.w-.00035f));
    auto top=[=](float4 s){return s.x>DRY?s.x+s.w:center;};
    float dx=(i>0&&i<NX-1)?(top(q[k+1])-top(q[k-1]))/(2*DX):0.f;
    float dz=(j>0&&j<NZ-1)?(top(q[k+NX])-top(q[k-NX]))/(2*DX):0.f;
    planes[k].w=center;planes[k+SIZE].w=dx;planes[k+SIZE*2].w=dz;
    planes[k+SIZE*3].w=a.x;planes[k+SIZE*4].w=a.y;planes[k+SIZE*5].w=a.z;
    if(k<SIZE-NX){
        planes[k+256-TILE].w=history[k].x;
        planes[k+256-TILE+SIZE-NX].w=history[k].y;
    }
}
struct Solver {
    Buffer<float4> a,b,drive;
    Buffer<float> shore,bed;
    Buffer<Wave> waves;
    Buffer<float2> history;
    bool active=false;
    int tick=-1680;
    void init(std::ifstream& input){
        char magic[8];input.read(magic,8);
        if(std::string(magic,8)!="OHRUN007")throw std::runtime_error("swash input missing");
        std::vector<float> ys(NX),floor(SIZE);
        input.read((char*)ys.data(),NX*4);input.read((char*)floor.data(),SIZE*4);
        shore.allocate(NX);shore.upload(ys.data(),NX);bed.allocate(SIZE);bed.upload(floor.data(),SIZE);
        auto s=spectrum();waves.allocate(LINES);waves.upload(s.data(),LINES);
        a.allocate(SIZE);b.allocate(SIZE);drive.allocate(NX);history.allocate(SIZE);
        active=true;
    }
    void reset(){
        if(!active)return;
        tick=-1680;
        resetWet<<<SIZE/256,256>>>(a.p,bed.p);
        damp<<<SIZE/256,256>>>(history.p,a.p,true);
    }
    void advanceTo(double seconds){
        if(!active)return;
        int target=int(std::round(seconds*120.));
        if(target<tick)reset();
        while(tick<target){
            force<<<2,256>>>(drive.p,waves.p,shore.p,(tick+.5f)*DT);
            update<<<SIZE/256,256>>>(b.p,a.p,shore.p,drive.p);
            std::swap(a.p,b.p);
            ++tick;
            if(tick%2==0)damp<<<SIZE/256,256>>>(history.p,a.p,false);
        }
    }
    void output(float4* grid)const{
        if(active)publish<<<SIZE/256,256>>>(grid+AREA+TILE,a.p,history.p);
    }
};
#endif
}
