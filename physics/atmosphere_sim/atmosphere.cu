#include <cuda_runtime.h>
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <cstring>
#include <string>
#include <stdexcept>
#include <vector>
#include "atmosphere.cuh"
#include "atmosphere_host.cuh"
#include "daylight.cuh"
#include "clearance.cuh"
#include "flow.cuh"
#include "multigrid.cuh"

// Host-side read-only payload. A frozen renderer needs the shared object
// and outlet table only. The standalone validation target reads valley.bin.
#ifdef ATM_EMBED_VALLEY
extern "C" {
extern const unsigned char _binary_valley_bin_start[] __attribute__((visibility("hidden")));
extern const unsigned char _binary_valley_bin_end[] __attribute__((visibility("hidden")));
}
#endif
namespace atm1848 {
static_assert(sizeof(Scene)==2128,"unexpected CUDA scene layout");
static void check(cudaError_t code){
    if(code!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}
template<class T> struct Buffer{
    T* p=nullptr;
    Buffer()=default;Buffer(const Buffer&)=delete;
    explicit Buffer(size_t n){allocate(n);}
    void allocate(size_t n){check(cudaMalloc(&p,n*sizeof(T)));}
    ~Buffer(){if(p)cudaFree(p);}
};
struct Texture {
    cudaArray_t array=nullptr;
    cudaTextureObject_t obj=0;
    int x,y,z;
    Texture()=default;Texture(const Texture&)=delete;
    template<class T>
    void allocate(int X,int Y,int Z,bool repeat=false,bool linear=true){
        x=X;y=Y;z=Z;
        cudaChannelFormatDesc desc=cudaCreateChannelDesc<T>();
        check(cudaMalloc3DArray(&array,&desc,make_cudaExtent(x,y,z)));
        cudaResourceDesc r={}; r.resType=cudaResourceTypeArray;
        r.res.array.array=array;
        cudaTextureDesc t={};
        t.normalizedCoords=repeat || !z;
        t.filterMode=linear?cudaFilterModeLinear:cudaFilterModePoint;
        t.readMode=cudaReadModeElementType;
        t.addressMode[0]=t.addressMode[1]=repeat?cudaAddressModeWrap:cudaAddressModeClamp;
        t.addressMode[2]=repeat && X==Z ? cudaAddressModeWrap : cudaAddressModeBorder;
        check(cudaCreateTextureObject(&obj,&r,&t,nullptr));
    }
    template<class T> void copy(T* ptr){
        cudaMemcpy3DParms p={};
        p.srcPtr=make_cudaPitchedPtr(ptr,x*sizeof(T),x,y);
        p.dstArray=array;
        p.extent=make_cudaExtent(x,y,z?z:1);
        p.kind=cudaMemcpyDeviceToDevice;
        check(cudaMemcpy3DAsync(&p));
    }
    ~Texture(){
        if(obj)cudaDestroyTextureObject(obj);
        if(array)cudaFreeArray(array);
    }
};
} // namespace atm1848
#include "region_index.cuh"
namespace atm1848 {
struct Plume {
    Domain d={};
    Buffer<float4> u,a,pu,pa,w,nu,na,render;
    Buffer<float> p,rhs,occ;
    Texture tex,coarse,maps[2];
    int n,cycles;
    bool mist=false;
    void setup(Scene& s,int q){
        Region& r=s.r[s.count++];
        d.nx=q==0?96:(q==1?160:240);
        d.ny=q==0?160:(q==1?256:384);
        d.nz=q==0?72:(q==1?120:184);
        d.h=20.f/d.nx;d.wind=.85f;d.seed=d.src[0].seed;
        float X=0,Y=1.e6f,Z=0;
        for(int k=0;k<d.count;++k){
            mist=mist || d.src[k].steam>0;
            auto a=d.src[k].center; X+=a.x/d.count;Z+=a.z/d.count;Y=fminf(Y,a.y);
        }
        r.origin=make_float3(X-6*s.windX+.5f*d.nz*d.h*s.windZ,Y-1.25f,Z-6*s.windZ-.5f*d.nz*d.h*s.windX);
        d.altitude=r.origin.y;d.humid=mist;
        auto rotate=[&](float3 p){
            return make_float3(s.windX*p.x+s.windZ*p.z,p.y,-s.windZ*p.x+s.windX*p.z);
        };
        for(int k=0;k<d.count;++k){
            auto& v=d.src[k].center;
            v=rotate(make_float3(v.x-r.origin.x,v.y-r.origin.y,v.z-r.origin.z));
            if(v.x<.5 || v.z<.5 || v.x>19.5 || v.y>(d.ny-5)*d.h || v.z>14.5)
                throw std::runtime_error("Emitter outside plume domain");
        }
        d.toSun=rotate(make_float3(-.51177605f,.66366514f,.54555830f));
        n=d.nx*d.ny*d.nz;cycles=q==0?1:2;
        for(auto b:{&u,&a,&pu,&pa,&w,&nu,&na,&render})b->allocate(n);
        p.allocate(n);rhs.allocate(n);occ.allocate(n/512);
        tex.allocate<float4>(d.nx,d.ny,d.nz);
        coarse.allocate<float>(d.nx/8,d.ny/8,d.nz/8,false,false);
        r.nx=d.nx;r.ny=d.ny;r.nz=d.nz;r.h=d.h;r.phase=d.seed;
        r.density=tex.obj;r.occupancy=coarse.obj;
        if(q>0)for(int k=0;k<2;k++){
            maps[k].allocate<float4>(d.nx,d.ny,d.nz);
            s.motion[s.count-1][k]=maps[k].obj;
        }
    }
    void start(float t){
        initFlow<<<n/256,256>>>(d,u.p,a.p,p.p,t);
        if(maps[0].obj)for(auto& m:maps)m.copy(a.p);
    }
    void advance(float dt,float t){
        int b=n/256;
        predict<<<b,256>>>(d,u.p,a.p,pu.p,pa.p,dt,t);
        curl<<<b,256>>>(d,pu.p,w.p);
        force<<<b,256>>>(d,u.p,a.p,pu.p,pa.p,w.p,nu.p,na.p,dt,t);
        applyForce<<<b,256>>>(d,pu.p,nu.p,u.p);
        std::swap(a.p,na.p);
        divRhs<<<b,256>>>(d,u.p,rhs.p);
        // Reuse the face-force slab (4*n floats) as V-cycle workspace.
        for(int sweep=0;sweep<cycles;++sweep)
            vcycle({d.nx,d.ny,d.nz},p.p,rhs.p,reinterpret_cast<float*>(nu.p),4);
        project<<<b,256>>>(d,u.p,p.p);
        if(maps[0].obj)for(int k=0;k<2;++k){
            int steps=int(lroundf(2.f/(3.f*dt)));
            if((int(lroundf(t/dt))+k*steps/2)%steps==0)check(cudaMemsetAsync(w.p,0,n*sizeof(float4)));
            else advectMap<<<b,256>>>(d,u.p,maps[k].obj,w.p,dt);
            maps[k].copy(w.p);
        }
    }
    void light(float dt){
        const float4* source=a.p;
        if(fabsf(dt)>1.e-6f){
            shutterFlow<<<n/256,256>>>(d,u.p,a.p,na.p,dt);
            source=na.p;
        }
        check(cudaMemsetAsync(occ.p,0,n/512*sizeof(float)));
        renderDensity<<<n/256,256>>>(d,source,render.p,occ.p);
        tex.copy(render.p);coarse.copy(occ.p);
        if(mist){
            for(int k=0;k<3;++k){
                dropletScatter<<<n/256,256>>>(d,render.p,w.p,tex.obj);
                tex.copy(w.p);
            }
        }
    }
};
// Trace regional solar extinction up through the gridded boundary layer.
// The third channel stores loss rather than T, giving a clear border.
__global__ void lightBasin(float4* packed,unsigned long long grid){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=valleyX*valleyZ*valleyY)return;
    int x=i%valleyX,z=(i/valleyX)%valleyZ,y=i/(valleyX*valleyZ);
    float3 p=make_float3(x+.5f,z+.5f,y+.5f);
    float3 d=make_float3(sun().x*5.f/(16.f*sun().y),1.f,sun().z*5.f/(16.f*sun().y));
    float tau=0.f;
    for(int j=0;j<valleyY-1-y;++j){
        float3 q=add(p,mul(d,j+.5f));
        float4 rho=tex3D<float4>(grid,q.x,q.y,q.z);
        tau+=rho.x+1.04f*rho.y;
    }
    packed[i].z=1.f-__expf(-tau*5.f/sun().y);
}
struct World {
    Scene s={};
    Texture sky,cloud,shadow,detail,diffuse,basin,index;
    Buffer<Scene> state;
    std::vector<std::unique_ptr<Plume>> regions;
    int tick=-1,substeps;
    World(const char* dir,int q){
        if(q<0 || q>2)throw std::invalid_argument("quality must be 0,1,2");
        std::string profile=std::getenv("ATM_PROFILE")?std::getenv("ATM_PROFILE"):"day";
        // Compatibility alias for integrations predating the Newport register.
        if(profile=="cinema")profile="day";
        bool cumulus=profile=="cumulus";
        if(cumulus)profile="day";
        if(profile!="sunday" && profile!="active" && profile!="study" && profile!="day")throw std::invalid_argument("unknown ATM_PROFILE");
        std::ifstream input(std::string(dir)+"/"+profile+".txt");
        if(!input)throw std::runtime_error("Cannot find atmosphere profile under "+std::string(dir));
        int idx;Outlet e;
        while(input>>idx){
            if(!(input>>e.center.x>>e.center.y>>e.center.z>>e.radius>>e.rate>>e.steam>>e.seed)
               ||idx<0 ||idx>=maxRegions ||idx>int(regions.size()))throw std::runtime_error("bad outlet");
            if(!(std::isfinite(e.center.x) && std::isfinite(e.center.y) && std::isfinite(e.center.z)
                 && e.radius>0 && e.radius<=4 && e.rate>=0 && e.rate<=2 && e.steam>=0 && e.steam<=4
                 && int(e.steam)==e.steam && std::isfinite(e.seed)))
                throw std::runtime_error("invalid physical outlet parameters");
            if(idx==int(regions.size()))regions.emplace_back(new Plume);
            Domain& d=regions[idx]->d;
            if(d.count>=8)throw std::runtime_error("too many outlets");
            d.src[d.count++]=e;
        }
        if(!input.eof())throw std::runtime_error("trailing data in outlet table");
        // Newport Barracks Form 3, row 24. The reported wind was from north.
        s.windX=0.f;s.windZ=1.f;s.cloudSpeed=7.65f;
        s.dry=.000066f;s.wet=.000056f;s.soot=.000024f;
        bool day=profile=="day";
        // Background aerosol optical depth at 550 nm. Preserve the measured
        // ground beam. The valley fraction stays near the river surface.
        if(day){
            float aod=.0473f;
            if(auto value=std::getenv("ATM_AOD550")){
                char* end=nullptr;
                aod=std::strtof(value,&end);
                if(end==value || *end || !std::isfinite(aod) || aod<0.f || aod>.35f)
                    throw std::invalid_argument("ATM_AOD550 must lie in [0,.35]");
            }
            s.dry=aod/1100.f;
        }
        s.flags=day?3.f:2.f;
        s.base=cumulus ? 1140.f:2690.f;
        if(cumulus)s.cloudSpeed=5.35f;
        substeps=q==2?2:1;
        for(auto& r:regions){
            auto pos=r->d.src[0].center;
            // Resolve close and far sources in separate domains. The two
            // nearest packets retain full resolution along the camera path.
            bool distant=pos.x>100.f || pos.x<-85.f || pos.z<-250.f;
            // An opt-in heavy-firing study brackets the blackest bituminous
            // exhaust. A banked fire keeps the same source as the day control.
            r->d.sootYield=profile=="study" ? 4.8f:1.36f;
            r->setup(s, day && distant ? std::max(0,q-1):q);
        }
        if(day && s.count<maxRegions){
            if(!std::getenv("ATM_ANALYTIC_VALLEY")){
                constexpr int n=valleyX*valleyZ*valleyY;
                std::vector<ushort2> v(n);
                char signature[8];uint32_t dims[3];
#ifdef ATM_EMBED_VALLEY
                constexpr size_t size=20+n*sizeof(ushort2);
                const unsigned char* source=_binary_valley_bin_start;
                if(size_t(_binary_valley_bin_end-source)!=size)
                    throw std::runtime_error("invalid embedded valley.bin length");
                std::memcpy(signature,source,8);
                std::memcpy(dims,source+8,12);
                std::memcpy(v.data(),source+20,n*sizeof(ushort2));
#else
                std::ifstream data(std::string(dir)+"/valley.bin",std::ios::binary);
                if(!data.read(signature,sizeof(signature))
                   || !data.read(reinterpret_cast<char*>(dims),sizeof(dims))
                   || !data.read(reinterpret_cast<char*>(v.data()),n*sizeof(ushort2))
                   || data.peek()!=std::char_traits<char>::eof())
                    throw std::runtime_error("missing or invalid valley.bin, check the packaged data");
#endif
                if(std::memcmp(signature,"OHIO1848",8) || dims[0]!=valleyX
                   || dims[1]!=valleyZ || dims[2]!=valleyY)
                    throw std::runtime_error("invalid valley.bin header");
                std::vector<float4> rho(n);
                for(int i=0;i<n;++i)rho[i]=make_float4(v[i].x*1.e-8f,v[i].y*1.e-8f,0,0);
                basin.allocate<float4>(valleyX,valleyZ,valleyY);
                Buffer<float4> tmp(n);
                check(cudaMemcpy(tmp.p,rho.data(),n*sizeof(float4),cudaMemcpyHostToDevice));
                basin.copy(tmp.p);
                lightBasin<<<n/256,256>>>(tmp.p,basin.obj);
                basin.copy(tmp.p);
                s.motion[maxRegions-1][0]=basin.obj;
                s.flags=float(int(s.flags)|4);
            }
        }
        RegionIndex().fill(s,index);
        state.allocate(1);
        {
            int N=256;
            sky.allocate<float4>(N,N,0);Buffer<float4> tmp(N*N);
            Buffer<Angular> prev(heights),next(heights);
            Buffer<float4> ambient(8192);
            check(cudaMemsetAsync(tmp.p,0,N*N*sizeof(float4)));
            check(cudaMemsetAsync(ambient.p,0,8192*sizeof(float4)));
            // The atmospheric solve is spectral. Convert to linear Rec.709 only
            // after integrating the CIE response over all 48 wavelength bins.
            for(Bands w:wavelengths){
                float ratio=s.dry/.000066f;
                w.km=make_float3(w.km.x*ratio,w.km.y*ratio,w.km.z*ratio);
                check(cudaMemsetAsync(prev.p,0,heights*sizeof(Angular)));
                for(int j=0;j<5;++j){
                    clearOrders<<<heights,256>>>(next.p,prev.p,w);
                    std::swap(next.p,prev.p);
                }
                initSky<<<N*N/256,256>>>(tmp.p,N,prev.p,w);
                localOrders<<<32,256>>>(ambient.p,prev.p,w);
            }
            sky.copy(tmp.p);s.atmosphere=sky.obj;
            diffuse.allocate<float4>(64,128,0);
            diffuse.copy(ambient.p);s.diffuse=diffuse.obj;
        }
        {
            int n=128;
            Buffer<float4> tmp(n*n*n);
            detail.allocate<float4>(n,n,n,true);
            micro<<<n*n*n/256,256>>>(tmp.p,n);
            detail.copy(tmp.p);s.detail=detail.obj;
        }
        int N=q==0?256:q==1?640:896,H=q==0?32:q==1?64:80;
        cloud.allocate<float4>(N,N,H,true);
        shadow.allocate<float>(N,N,0,true);
        {
            Buffer<float4> tmp(N*N*H);
            int b=N*N*H/256;
            float veil=std::getenv("ATM_VEIL")?std::stof(std::getenv("ATM_VEIL")):(day?.85f:0.f);
            if(!(veil>=0 && veil<=1))throw std::invalid_argument("ATM_VEIL must be in [0,1]");
            condensate<<<b,256>>>(tmp.p,N,H,cumulus?.56f:.768f,veil);
            cloud.copy(tmp.p);
            float span=cumulus ? period:2.f*period;
            directCloud<<<b,256>>>(tmp.p,N,H,cloud.obj,span);cloud.copy(tmp.p);
            for(int i=0;i<4;++i){
                scatterCloud<<<b,256>>>(tmp.p,N,H,cloud.obj,span);cloud.copy(tmp.p);
            }
            Buffer<float> buf(N*N);
            projectCloud<<<N*N/256,256>>>(buf.p,N,s.base,cloud.obj);
            shadow.copy(buf.p);s.cloud=cloud.obj;s.shadow=shadow.obj;
            Buffer<unsigned> wet(8192);
            check(cudaMemsetAsync(wet.p,0,8192*sizeof(unsigned)));
            markWet<<<b,256>>>(tmp.p,N,H,wet.p);
            clearanceBins<<<32,256>>>(wet.p,buf.p,N,H,span);
            packClearance<<<b,256>>>(tmp.p,N,H,buf.p);
            cloud.copy(tmp.p);
        }
        check(cudaGetLastError());check(cudaDeviceSynchronize());
    }
    const void* sample(double t){
        if(!std::isfinite(t)||t<0||t>86400)throw std::invalid_argument("invalid time");
        int hz=24*substeps,target=int(std::round(t*hz));
        if(!regions.empty()){
            if(tick<0 || tick>target){
                tick=-8*hz;
                for(auto& r:regions)r->start(-8.f);
            }
            if(tick!=target || s.t!=float(t)){
                while(tick<target){
                    ++tick;
                    for(auto& r:regions)r->advance(1.f/hz,float(tick)/hz);
                }
                for(auto& r:regions)r->light(float(t-double(target)/hz));
            }
        }
        s.t=t;
        check(cudaGetLastError());
        check(cudaMemcpyAsync(state.p,&s,sizeof(s),cudaMemcpyHostToDevice));
        return state.p;
    }
};
Engine::Engine(const char* dir,int q):impl(new World(dir,q)){}
Engine::~Engine(){delete static_cast<World*>(impl);}
const void* Engine::sample(double t){return static_cast<World*>(impl)->sample(t);}
void Engine::reset(){static_cast<World*>(impl)->tick=-1;}
int Engine::count()const{return static_cast<World*>(impl)->s.count;}
const void* Engine::volume(int i)const{return static_cast<World*>(impl)->regions.at(i)->render.p;}
const void* Engine::descriptor()const{return &static_cast<World*>(impl)->s;}
thread_local std::string failure;
extern "C" {
const char* atm_error(){return failure.c_str();}
Engine* atm_new(const char* dir,int q){
    try{return new Engine(dir,q);}catch(const std::exception& e){failure=e.what();return nullptr;}
}
void atm_destroy(Engine* p){delete p;}
void atm_reset(Engine* p){p->reset();}
const void* atm_sample(Engine* p,double t){
    try{return p->sample(t);}catch(const std::exception& e){failure=e.what();return nullptr;}
}
int atm_bytes(){return sizeof(Scene);}
size_t atm_basin_bytes(){
#ifdef ATM_EMBED_VALLEY
    return _binary_valley_bin_end-_binary_valley_bin_start;
#else
    return 0;
#endif
}
int atm_count(Engine* p){return p->count();}
const void* atm_volume(Engine* p,int i,float* meta){
    if(i<0 || i>=p->count())return nullptr;
    auto& r=static_cast<const Scene*>(p->descriptor())->r[i];
    meta[0]=r.nx;meta[1]=r.ny;meta[2]=r.nz;
    meta[3]=r.origin.x;meta[4]=r.origin.y;meta[5]=r.origin.z;meta[6]=r.h;
    return p->volume(i);
}
}
}
