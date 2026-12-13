// Whole-reach 2 m C grid in Cartesian world space. Surround the actual bend
// with dry cells to avoid seams in the shear-mapped optical grid.
namespace reach {
constexpr int NX=1664,NZ=1152,NUM=NX*NZ;
constexpr float DX=2.f,DTS=1.f/12.f,Z0=-1744.f;
struct State { float4 *q,*next,*ref; const float* floor;const float* draft; };
__device__ float flux(float h,float r){
    return h>0&&r>0?.5f*(h+r):0;
}
__global__ void init(State s,const float4* grid){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    int i=k%NX,j=k/NX;
    float x=i*DX-768,z=j*DX+Z0;
    float4 bank=grid[BANK+8*i];
    float d=fminf(.345f*(z-bank.x),.052f*(bank.y-z));
    float h=fmaxf(0.f,fminf(d,s.floor?s.floor[k]:6.25f-.53f*sinf(.032f*x+.021f*z)));
    // Smooth the channel tangent over 150 m. Centreline direction is used
    // offshore, while the near-bank tangent turns flow along either margin.
    int ia=max(0,8*i-300),ib=min(W-1,8*i+300);
    float4 a=grid[BANK+ia],b=grid[BANK+ib];
    float f=sat((z-bank.x)/(bank.y-bank.x));
    float slope=4.f*mixf(b.x-a.x,b.y-a.y,f)/(ib-ia);
    float bend=fade((fabsf(x)-105.f)/260.f);
    slope=mixf(.029f/.62f,slope,bend);
    float speed=current(h,s.floor!=nullptr)*rsqrtf(1.f+slope*slope);
    float u=speed,v=speed*slope;
    // Fulton shipyard and floating mills. Keep the flow beneath their
    // shallow draughts. Continuity uses the available column only.
    if(s.draft&&s.draft[k]>0.f&&h>0.f){
        float block=fminf(.94f,s.draft[k]/h);
        h*=1.f-block;
        u*=1.f-.74f*block;v*=1.f-.74f*block;
    }
    float C=.68f+.84f*expf(-h)+.065f*sinf(.062f*x+.38f*z+sinf(.097f*x));
    s.ref[k]=make_float4(h,u,v,C);
    s.q[k]=make_float4(0,u,v,C);
}
__global__ void stepVelocity(State s){
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    int i=k%NX,j=k/NX;
    float4 base=s.ref[k];
    if(i==0||i==NX-1||j==0||j==NZ-1||base.x<=0){
        s.next[k]=make_float4(0,base.y,base.z,base.w);return;
    }
    const float4 *p=s.q+k;
    float4 c=p[0],l=p[-1],r=p[1],n=p[-NX],b=p[NX];
    float u=.5f*(c.y+l.y),v=.5f*(c.z+n.z);
    float D=DTS/DX;
    float relax=DTS*(.054f+.018f/(base.x+.35f));
    float E=fade(fminf(i,NX-1-i)/26.f);
    float U=c.y-D*(upwind(c.y,l.y,r.y,u)+upwind(c.y,n.y,b.y,v)+9.81f*(r.x-c.x))
                     +relax*(base.y-c.y);
    float V=c.z-D*(upwind(c.z,l.z,r.z,u)+upwind(c.z,n.z,b.z,v)+9.81f*(b.x-c.x))
                     +relax*(base.z-c.z);
    if(s.draft&&s.draft[k]>0.f){
        // Quadratic face drag. The draft mask is area averaged.
        float f=1.f/(1.f+1.37f*DTS*s.draft[k]*hypotf(u,v)/fmaxf(.19f,base.x));
        U*=f;V*=f;
    }
    U=s.ref[k+1].x>0?mixf(base.y,U,E):0;
    V=s.ref[k+NX].x>0?mixf(base.z,V,E):0;
    // Settling/resuspension tends toward the depth-dependent clay profile.
    float C=c.w-D*(upwind(c.w,l.w,r.w,u)+upwind(c.w,n.w,b.w,v))
          +DTS*(.024f*(base.w-c.w)+.014f*expf(-base.x)*hypotf(u,v));
    s.next[k]=make_float4(c.x,U,V,C);
}
__global__ void stepLevel(State s){
    int k=blockIdx.x*blockDim.x+threadIdx.x,i=k%NX,j=k/NX;
    const float4 *b=s.ref+k;
    float h=b->x;
    if(i==0||i==NX-1||j==0||j==NZ-1||h<=0)return;
    float4 *p=s.next+k;
    float div=flux(h,b[1].x)*p->y-flux(h,b[-1].x)*p[-1].y+
              flux(h,b[NX].x)*p->z-flux(h,b[-NX].x)*p[-NX].z;
    p->x=(p->x-(DTS/DX)*div)*(.993f*fade(fminf(i,NX-1-i)/26.f));
}
__device__ float4 sample(State s,float x,float z){
    float u=fminf(NX-1.01f,fmaxf(0.f,(x+768.f)/DX));
    float v=fminf(NZ-1.01f,fmaxf(0.f,(z-Z0)/DX));
    int i=int(u),j=int(v);
    return rect(s.q,i,j,NX,u-i,v-j);
}
__device__ float floorDepth(State s,float x,float z){
    if(!s.floor)return 6.25f-.53f*sinf(.032f*x+.021f*z);
    float u=fminf(NX-1.01f,fmaxf(0.f,(x+768.f)/DX));
    float v=fminf(NZ-1.01f,fmaxf(0.f,(z-Z0)/DX));
    int i=int(u),j=int(v);
    const float* p=s.floor+i+j*NX;
    return mixf(mixf(p[0],p[1],u-i),mixf(p[NX],p[NX+1],u-i),v-j);
}
struct Solver {
    Buffer<float4> a,b,ref;
    State state{};
    Buffer<float> floor,draft;
    void allocate(std::ifstream& input,bool surveyed,bool fulton){
        if(surveyed){
            std::vector<float> map(NUM);
            input.read((char*)map.data(),NUM*sizeof(float));
            floor.allocate(NUM);
            floor.upload(map.data(),NUM);
        }
        if(fulton){
            char tag[8];input.read(tag,8);
            int count=0;input.read((char*)&count,sizeof(int));
            if(std::string(tag,8)!="OHFAR007"||count<1||count>NUM)
                throw std::runtime_error("Fulton hull mask missing or corrupt");
            std::vector<int> ids(count);
            std::vector<float> depths(count),map(NUM,0.f);
            input.read((char*)ids.data(),count*sizeof(int));
            input.read((char*)depths.data(),count*sizeof(float));
            for(int j=0;j<count;++j){
                if(ids[j]<0||ids[j]>=NUM||!(depths[j]>0&&depths[j]<3.f))
                    throw std::runtime_error("invalid shipyard depth");
                map[ids[j]]=depths[j];
            }
            draft.allocate(NUM);
            draft.upload(map.data(),NUM);
        }
        a.allocate(NUM);b.allocate(NUM);ref.allocate(NUM);
        state={a.p,b.p,ref.p,floor.p,draft.p};
    }
    void reset(const float4* g){
        init<<<NUM/256,256>>>(state,g);
    }
    void step(){
        stepVelocity<<<NUM/256,256>>>(state);
        stepLevel<<<NUM/256,256>>>(state);
        std::swap(state.q,state.next);
    }
};
}
