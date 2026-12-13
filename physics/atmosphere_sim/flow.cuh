#pragma once
namespace atm1848 {
// Velocities on positive cell faces. Scalars at centers (extinction, vapor, droplets, K excess).
struct Outlet {float3 center; float radius,rate,steam,seed;};
struct Domain {
    int nx,ny,nz,count,humid;
    float h,wind,altitude,seed,sootYield;
    float3 toSun;
    Outlet src[8];
};
struct Cell {
    int i,x,y,z,Y,Z;
    __device__ Cell(const Domain& d){
        i=blockIdx.x*blockDim.x+threadIdx.x; Y=d.nx; Z=Y*d.ny;
        x=i%Y; y=(i/Y)%d.ny; z=i/Z;
    }
    __device__ float3 point(){return make_float3(x+.5f,y+.5f,z+.5f);}
    __device__ bool edge(const Domain& d){
        return x<1 || y<1 || z<1 || x>=d.nx-1 || y>=d.ny-1 || z>=d.nz-1;
    }
};
#define DF __device__ __forceinline__
DF float3 xyz(float4 a){return make_float3(a.x,a.y,a.z);}
DF float4 vec(float3 a,float w){return make_float4(a.x,a.y,a.z,w);}
DF float4 plus4(float4 a,float4 b){return make_float4(a.x+b.x,a.y+b.y,a.z+b.z,a.w+b.w);}
DF float4 scale4(float4 a,float b){return make_float4(a.x*b,a.y*b,a.z*b,a.w*b);}
DF float4 interp(float4 a,float4 b,float t){return plus4(scale4(a,1.f-t),scale4(b,t));}
DF float4 min4(float4 a,float4 b){return make_float4(fminf(a.x,b.x),fminf(a.y,b.y),fminf(a.z,b.z),fminf(a.w,b.w));}
DF float4 max4(float4 a,float4 b){return make_float4(fmaxf(a.x,b.x),fmaxf(a.y,b.y),fmaxf(a.z,b.z),fmaxf(a.w,b.w));}
DF float3 cross3(float3 a,float3 b){
    return make_float3(a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x);
}
struct Stencil {
    int b,Y,Z;
    float x,y,z;
    DF Stencil(const Domain& d,float3 q){
        q.x=fminf(d.nx-1.001f,fmaxf(0.f,q.x-.5f));
        q.y=fminf(d.ny-1.001f,fmaxf(0.f,q.y-.5f));
        q.z=fminf(d.nz-1.001f,fmaxf(0.f,q.z-.5f));
        Y=d.nx; Z=d.nx*d.ny;
        b=int(q.x)+Y*int(q.y)+Z*int(q.z);
        x=q.x-int(q.x); y=q.y-int(q.y); z=q.z-int(q.z);
    }
    template<bool limit=false>
    DF float4 read(const float4* f,float4 delta=make_float4(0,0,0,0)){
        f+=b;
        float4 a=f[0],c=f[1],e=f[Y],g=f[Y+1],j=f[Z],l=f[Z+1],m=f[Z+Y],o=f[Z+Y+1];
        float4 u=interp(interp(interp(a,c,x),interp(e,g,x),y),interp(interp(j,l,x),interp(m,o,x),y),z);
        if(!limit)return u;
        float4 lo=min4(min4(min4(a,c),min4(e,g)),min4(min4(j,l),min4(m,o)));
        float4 hi=max4(max4(max4(a,c),max4(e,g)),max4(max4(j,l),max4(m,o)));
        return max4(lo,min4(hi,plus4(u,delta)));
    }
};
DF float3 centerVel(Cell c,const float4* vel){
    return mul(add(xyz(vel[c.i]),make_float3(vel[c.i-1].x,vel[c.i-c.Y].y,vel[c.i-c.Z].z)),.5f);
}
// Velocity is staggered. At an x face its x component is known there.
// The transverse components live at the four adjacent y and z faces.
DF float3 faceVelocity(const Cell& c,const float4* u,int axis){
    int i=c.i, Y=c.Y,Z=c.Z;
    int stride=axis==0 ? 1:(axis==1 ? Y:Z);
    float4 a=u[i],b=u[i+stride];
    return make_float3(axis==0?a.x:.25f*(a.x+b.x+u[i-1].x+u[i+stride-1].x),
                       axis==1?a.y:.25f*(a.y+b.y+u[i-Y].y+u[i+stride-Y].y),
                       axis==2?a.z:.25f*(a.z+b.z+u[i-Z].z+u[i+stride-Z].z));
}
// The offset of a positive-face component relative to cell centers cancels
// when both the departure and interpolated field have the same staggering.
template<int axis>
DF float advectFace(const Domain& d,Cell c,const float4* u,float delta){
    float3 q=sub(c.point(),mul(faceVelocity(c,u,axis),delta));
    float4 a=Stencil(d,q).read(u);
    return axis==0?a.x:(axis==1?a.y:a.z);
}
DF float3 centeredCurl(Cell c,const float4* u,float invH){
    int i=c.i, Y=c.Y, Z=c.Z;
    // Average the two positive faces to the derivative's center on either
    // side. There is no read beyond the one-cell Dirichlet pressure shell.
    float dwdy=(u[i+Y].z+u[i+Y-Z].z)-(u[i-Y].z+u[i-Y-Z].z);
    float dvdz=(u[i+Z].y+u[i+Z-Y].y)-(u[i-Z].y+u[i-Z-Y].y);
    float dudz=(u[i+Z].x+u[i+Z-1].x)-(u[i-Z].x+u[i-Z-1].x);
    float dwdx=(u[i+1].z+u[i+1-Z].z)-(u[i-1].z+u[i-1-Z].z);
    float dvdx=(u[i+1].y+u[i+1-Y].y)-(u[i-1].y+u[i-1-Y].y);
    float dudy=(u[i+Y].x+u[i+Y-1].x)-(u[i-Y].x+u[i-Y-1].x);
    return mul(make_float3(dwdy-dvdz,dudz-dwdx,dvdx-dudy),.25f*invH);
}
DF float3 centeredForce(Cell c,const float4* a){
    int i=c.i;
    return mul(add(xyz(a[i]),make_float3(a[i+1].x,a[i+c.Y].y,a[i+c.Z].z)),.5f);
}
DF float3 windAt(const Domain& d,float3 p,float t){
    float h=fmaxf(2.f,d.altitude+p.y);
    float speed=d.wind*__powf(h*.1f,.16f);
    float g=.21f*__sinf(.72f*t+.12f*p.z+d.seed)+.135f*__sinf(1.39f*t+.38f*p.y);
    return make_float3(speed+g,.065f*__sinf(t*.91f+d.seed+.2f*p.z),.21f*__sinf(.84f*t-.14f*p.y+.5f*d.seed));
}
__global__ void initFlow(Domain d,float4* u,float4* a,float* pr,float t){
    Cell c(d);
    u[c.i]=vec(windAt(d,mul(c.point(),d.h),t),0);
    a[c.i]=make_float4(0,0,0,0);pr[c.i]=0;
}
// Viscous incompressible flow. Semi-Lagrangian predictor on a staggered grid.
__global__ void predict(Domain d,const float4* u,const float4* a,float4* v1,float4* a1,float dt,float t){
    Cell c(d);int i=c.i;
    if(c.edge(d)){
        v1[i]=vec(windAt(d,mul(c.point(),d.h),t),0);
        a1[i]=make_float4(0,0,0,0);return;
    }
    float3 vel=centerVel(c,u);
    float3 q=sub(c.point(),mul(vel,dt/d.h));
    Stencil st(d,q);
    a1[i]=st.read(a);
    float3 u0=make_float3(advectFace<0>(d,c,u,dt/d.h),advectFace<1>(d,c,u,dt/d.h),
                          advectFace<2>(d,c,u,dt/d.h));
    float3 lap=sub(add(add(xyz(u[i+1]),xyz(u[i-1])),add(add(xyz(u[i+c.Y]),xyz(u[i-c.Y])),
                     add(xyz(u[i+c.Z]),xyz(u[i-c.Z])))),mul(xyz(u[i]),6.f));
    v1[i]=vec(add(u0,mul(lap,.003f*dt/(d.h*d.h))),0);
}
__global__ void curl(Domain d,const float4* u,float4* vort){
    Cell c(d); int i=c.i;
    if(c.edge(d)){vort[i]=make_float4(0,0,0,0);return;}
    float3 w=centeredCurl(c,u,1.f/d.h);
    vort[i]=vec(w,sqrtf(dot3(w,w)));
}
__global__ void force(Domain d,const float4* u,const float4* a,const float4* u1,const float4* a1,
                      const float4* vort,float4* out,float4* fields,float dt,float t){
    Cell c(d); int i=c.i;
    if(c.edge(d)){out[i]=make_float4(0,0,0,0);fields[i]=a1[i];return;}
    float3 p=mul(c.point(),d.h);
    float3 rel=mul(centerVel(c,u),dt/d.h);
    // Reverse advection estimates truncation error. Limit to the donor cube.
    Stencil rev(d,add(c.point(),rel)),src(d,sub(c.point(),rel));
    float4 err=scale4(plus4(a[i],scale4(rev.read(a1),-1.f)),.5f);
    float4 f=src.read<true>(a,err);
    float3 g=make_float3(vort[i+1].w-vort[i-1].w,vort[i+c.Y].w-vort[i-c.Y].w,vort[i+c.Z].w-vort[i-c.Z].w);
    float3 vc=cross3(mul(g,rsqrtf(dot3(g,g)+1.e-8f)),xyz(vort[i]));
    float3 accel=mul(vc,2.7f*d.h);
    accel.y+=9.81f*(f.w/(286.15f+f.w)-.0018f*f.x);
    f.x*=__expf(-.047f*dt);
    if(d.humid){
        // Unresolved turbulent mixing of moist enthalpy. This is a convex
        // six-face flux at every supported grid spacing and time step. Use
        // vapor, suspended liquid and sensible heat in the same exchange.
        float4 sum=plus4(plus4(a1[i-1],a1[i+1]),plus4(plus4(a1[i-c.Y],a1[i+c.Y]),plus4(a1[i-c.Z],a1[i+c.Z])));
        float weight=fminf(.16f,.014f*dt/(d.h*d.h));
        float4 mixed=interp(f,scale4(sum,1.f/6.f),6.f*weight);
        f.y=mixed.y;f.z=mixed.z;
        if(f.y+f.z>1.e-6f)f.w=mixed.w;
    }
    // Humid jets entrain air and dilute both phases together as they cool.
    float dilution=__expf(-dt*(f.y+f.z>1.e-6f?.83f:.56f));
    f.w*=dilution;
    // Excess mixing ratio in g/kg. Relax vapor toward a local saturation
    // curve and return latent heat to the parcel as droplets form.
    if(f.y+f.z>1.e-6f){
        // Solve q_v - c = q_sat(T + L_v*c/c_p) - q_ambient. Implicit
        // latent heat avoids a stiff evaporation/condensation oscillation.
        // Water saturation over liquid (Magnus), at estimated 1000 hPa
        // station pressure. The signed 15:00 local reading was 56 F. The
        // unmeasured RH is set to the world-contract estimate of 55 percent.
        constexpr float Ta=13.f, RH=.55f, P=1000.f;
        float ea=RH*6.112f*__expf(17.67f*Ta/(243.5f+Ta));
        float qa=622.f*ea/(P-ea);
        float c0=0.f;
        #pragma unroll
        for(int it=0;it<6;it++){
            float tc=fmaxf(0.f,fminf(91.f,Ta+f.w+2.35f*c0));
            float b=1.f/(243.5f+tc);
            float es=6.112f*__expf(17.67f*tc*b);
            float qs=622.f*es/(P-es);
            float dqs=qs*(17.67f*243.5f)*b*b*(P/(P-es));
            float residual=f.y-c0-(qs-qa);
            c0=fminf(f.y,fmaxf(-f.z,c0+residual/(1.f+2.35f*dqs)));
        }
        float cond=c0*(1.f-__expf(-dt*16.f));
        f.y=(f.y-cond)*dilution;
        f.z=(f.z+cond)*dilution;
        f.w=fmaxf(-6.f,f.w+2.35f*cond*dilution);
    }
    float3 jet=v(0.f);float fraction=0.f;
    for(int k=0;k<d.count;++k){
        Outlet e=d.src[k]; float3 r=sub(p,e.center);
        float rad=fmaxf(e.radius,d.h*1.25f);
        float r2=(r.x*r.x+r.z*r.z)/(rad*rad);
        if(r2>1.44f || r.y<-.55f*d.h || r.y>2.25f*d.h)continue;
        float b=t+e.seed;
        float fire=.74f+.13f*__sinf(2.1f*b)+.09f*__sinf(4.7f*b)+.04f*__sinf(12.5f*b);
        float pulse=e.steam?(.07f+.93f*herm(sat(1.1f+1.65f*__sinf(1.67f*b)))):fire;
        float strength=e.rate*pulse;
        if(e.steam==2.f){
            float valve=herm(sat((t-33.6f)/.14f))*herm(sat((35.13f-t)/.29f));
            strength=e.rate*valve*(.92f+.08f*__sinf(19.1f*t));
            if(strength<=0.f)continue;
        }
        if(e.steam>=3.f){
            float mid=e.steam==3.f?19.25f:39.8f;
            float age=t-mid;
            float release=herm(sat((age+1.24f)/.22f))*herm(sat((1.06f-age)/.48f));
            // An irregular pressure release on a moored packet, distinct from
            // the alternating underway exhaust or repeated pumping rhythm.
            float wisp=e.steam==3.f ? .42f*herm(sat((t-10.7f)/.28f))*herm(sat((13.35f-t)/.62f)) : 0.f;
            strength=e.rate*(release+wisp)*(.91f+.065f*__sinf(14.73f*b)+.025f*__sinf(29.3f*b));
            if(strength<.001f)continue;
        }
        float blend=herm(sat((1.4f-r2)*1.7f))*herm(sat(2.25f-r.y/d.h));
        float speed=(e.steam?6.1f:4.7f)*sqrtf(strength);
        float3 jetK=make_float3(.3f*__sinf(12.f*b+2.f*r.z),speed*(1.f-.20f*r2),.22f*__sinf(9.3f*b+4.f*r.x));
        jet=mix3(jet,jetK,blend);
        fraction+=blend*(1.f-fraction);
        float4 emitted=e.steam?make_float4(0,111.f*strength,0,26.f*strength)
                               :make_float4(d.sootYield*strength,0,0,121.f*strength);
        f=interp(f,emitted,blend);
    }
    // Average momentum increments onto positive faces in a separate launch.
    float3 vel=centerVel(c,u1);
    float3 dv=mul(add(accel,mul(sub(windAt(d,p,t),vel),.087f)),dt);
    out[i]=vec(add(mul(dv,1.f-fraction),jet),fraction);
    fields[i]=f;
}
__global__ void applyForce(Domain d,const float4* predicted,const float4* increments,float4* u){
    Cell c(d);int i=c.i;
    if(c.edge(d)){u[i]=predicted[i];return;}
    float3 f=make_float3(increments[i+1].w,increments[i+c.Y].w,increments[i+c.Z].w);
    float3 retain=sub(v(1.f),mul(add(v(increments[i].w),f),.5f));
    u[i]=vec(add(rgb(xyz(predicted[i]),retain),centeredForce(c,increments)),0);
}
// Solve Laplacian(p) = h div(u) in grid units, p = physical pressure * dt / (rho*h).
__global__ void divRhs(Domain d,const float4* u,float* rhs){
    Cell c(d);int i=c.i;
    if(c.edge(d)){rhs[i]=0;return;}
    float4 a=u[i];rhs[i]=(a.x-u[i-1].x)+(a.y-u[i-c.Y].y)+(a.z-u[i-c.Z].z);
}
__global__ void project(Domain d,float4* u,const float* pr){
    Cell c(d);int i=c.i;
    if(c.x==d.nx-1 || c.y==d.ny-1 || c.z==d.nz-1)return;
    float3 grad=sub(make_float3(pr[i+1],pr[i+c.Y],pr[i+c.Z]),v(pr[i]));
    u[i]=vec(sub(xyz(u[i]),grad),0.f);
}
DF float2 optical(float4 a){return make_float2(a.x,a.z*.24f);}
// Semi-Lagrangian inverse flow maps. Periodic resets alternate so the map
// being reset has zero weight at its reset instant. Units: metres displaced.
__global__ void advectMap(Domain d,const float4* u,unsigned long long tex,float4* scratch,float dt){
    Cell c(d);
    float3 dx=mul(c.edge(d)?xyz(u[c.i]):centerVel(c,u),dt);
    float3 q=sub(c.point(),mul(dx,1.f/d.h));
    float3 old=xyz(tex3D<float4>(tex,q.x,q.y,q.z));
    scratch[c.i]=vec(add(old,dx),0);
}
// Motion within a shutter interval follows the projected flow. Advect a
// scratch view only so subframes cannot feed back into future simulation.
__global__ void shutterFlow(Domain d,const float4* u,const float4* a,float4* dst,float dt){
    Cell c(d);
    if(c.edge(d)){dst[c.i]=a[c.i];return;}
    float3 q=sub(c.point(),mul(centerVel(c,u),dt/d.h));
    dst[c.i]=Stencil(d,q).read(a);
}
__global__ void renderDensity(Domain d,const float4* a,float4* dst,float* occ){
    Cell c(d);int i=c.i;
    float2 k=optical(a[i]);
    float edge=herm(sat((d.nx-c.x-1)/(d.nx*.17f)))*herm(sat((d.ny-c.y-1)/(d.ny*.17f)))
              *herm(sat(fminf(c.z,d.nz-c.z-1)/(d.nz*.09f)));
    k.x*=edge;k.y*=edge;
    float tau=0,up=0;
    if(k.x+k.y>1.e-6f){
        float3 q=c.point();
        for(float l=.5f;l<d.ny;l+=1.f){
            float3 p=add(q,mul(d.toSun,l));
            if(p.x<=0 || p.y>=d.ny || p.z<=0 || p.z>=d.nz || p.x>=d.nx)break;
            float2 den=optical(Stencil(d,p).read(a));
            tau+=d.h*(den.x+den.y);
            if(tau>8.f)break;
        }
        for(int j=i+c.Y;j<(c.z+1)*c.Z;j+=c.Y){
            float2 den=optical(a[j]);up+=d.h*(den.x+den.y);
        }
        int X=d.nx/8,Y=d.ny/8;
        // Dilate by one cell so empty-space traversal never misses the trilinear support.
        for(int z=max(0,c.z-1)/8;z<=min(d.nz-1,c.z+1)/8;++z)
        for(int y=max(0,c.y-1)/8;y<=min(d.ny-1,c.y+1)/8;++y)
        for(int x=max(0,c.x-1)/8;x<=min(d.nx-1,c.x+1)/8;++x)
            atomicExch(occ+x+X*(y+Y*z),1.f);
    }
    dst[i]=make_float4(k.x,k.y,__expf(-tau),.35f+.65f*__expf(-.63f*up));
}
// Successive diffuse orders for steam. Store the converged sky-equivalent
// intensity in the renderer's w channel only; raw diagnostics retain T_sky.
// The single anisotropic solar scatter is evaluated along the actual view.
__global__ void dropletScatter(Domain d,const float4* raw,float4* dst,unsigned long long field){
    Cell c(d); int i=c.i;
    float4 f=raw[i];
    if(f.y<.0001f){dst[i]=f;return;}
    float J=0.f;
    for(int j=0;j<14;j++){
        float3 dir;
        if(j<6){
            float s=(j&1)?1.f:-1.f;
            dir=make_float3(j<2?s:0,j>=2 && j<4?s:0,j>=4?s:0);
        }else{
            int k=j-6;
            dir=mul(make_float3((k&1)?1.f:-1.f,(k&2)?1.f:-1.f,(k&4)?1.f:-1.f),.57735027f);
        }
        float L=0,T=1,dist=0;
        for(float ds=.62f;ds<6.1f;ds*=1.32f){
            float3 q=add(c.point(),mul(dir,dist+.5f*ds));
            if(q.x<=0 || q.y<=0 || q.z<=0 || q.x>=d.nx || q.y>=d.ny || q.z>=d.nz)break;
            float4 t=tex3D<float4>(field,q.x,q.y,q.z);
            float k=t.x+t.y;
            float tr=__expf(-ds*d.h*k);
            // Ambient reference .52, normal solar irradiance/pi 1.23.
            float source=(t.w+.59f*t.z)*(.999f*t.y+.23f*t.x)/fmaxf(k,1.e-8f);
            L+=T*(1.f-tr)*source;
            T*=tr;dist+=ds;
        }
        J+=L+T*(dir.y>0?1.09f:(dir.y<0?.33f:.91f));
    }
    f.w=J/14.f;
    dst[i]=f;
}
#undef DF
}
