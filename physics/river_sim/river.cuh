#pragma once
// Include after CUDA vector types. All distances are metres. World +Y is up.
namespace ohio {
enum : int { W=13312,H=2048,N=512,AREA=W*H,BANDS=4,TILE=N*N,
             BANK=AREA+BANDS*TILE, HYDRO=BANK+W, HULL=HYDRO+AREA,EAST=HULL+4800*400,COUNT=EAST+1536*1088 };
#define OH_D __device__ __forceinline__
OH_D float sat(float x){return fminf(1.f,fmaxf(0.f,x));}
OH_D float fade(float x){x=sat(x);return x*x*(3.f-2.f*x);}
OH_D float mixf(float a,float b,float s){return a+(b-a)*s;}
OH_D float4 blend(float4 a,float4 b,float s){
    return make_float4(mixf(a.x,b.x,s),mixf(a.y,b.y,s),mixf(a.z,b.z,s),mixf(a.w,b.w,s));
}
OH_D float4 rect(const float4* q,int i,int j,int w,float u,float v){
    const float4* a=q+i+j*w;
    return blend(blend(a[0],a[1],u),blend(a[w],a[w+1],u),v);
}
OH_D float4 bank(const float4* q,float x){
    float a=fminf(W-1.001f,fmaxf(0.f,(x+768.f)*4.f));
    int i=int(a);
    return blend(q[BANK+i],q[BANK+i+1],a-i);
}
OH_D float4 field(const float4 *p,float x,float z,float4 k){
    float u=fminf(W-1.001f,fmaxf(0.f,(x+768.f)*4.f));
    float v=fminf(H-1.001f,fmaxf(0.f,(z-k.x+16.f)*k.z));
    return rect(p,int(u),int(v),W,u-int(u),v-int(v));
}
// Wetting and drying model. Fields are in the auxiliary lane of the
// spectrum. The visible array and all public offsets remain unchanged.
OH_D bool runupPatch(const float4* grid,float x,float z){
    return x>552.f&&x<583.937f&&z>357.f&&z<372.872f&&grid[AREA+152].w==1852.f;
}
OH_D float swashChannel(const float4* grid,float x,float z,int channel){
    float u=(x-552.f)*16.f,v=(z-357.f)*16.f;
    int i=int(u),j=int(v);
    const float4* a=grid+AREA+512*j+i;
    a+=channel<6?TILE+channel*131072:256+(channel-6)*130560;
    return mixf(mixf(a[0].w,a[1].w,u-i),mixf(a[512].w,a[513].w,u-i),v-j);
}
OH_D float swashWeight(float x,float z,float south){
    float edge=fminf(fminf(x-552.f,583.93f-x),fminf(z-357.f,372.86f-z));
    return fade(edge*.59f)*fade((2.67f-south+z)*.81f)*fade((south+.89f-z)*2.6f);
}
// Returns local water Y, wet film depth, receding peak Y and wet age in
// seconds. Outside the solved intertidal zone w=-1. Dry ground is not water.
OH_D float4 runup(const float4* grid,float x,float z){
    if(!grid||!runupPatch(grid,x,z)||swashWeight(x,z,bank(grid,x).y)<=.001f)
        return make_float4(0,0,0,-1);
    return make_float4(swashChannel(grid,x,z,0),swashChannel(grid,x,z,3),
                       swashChannel(grid,x,z,6),swashChannel(grid,x,z,7));
}
OH_D void filmWave(const float4* grid,float x,float z,float south,float4& q){
    if(!runupPatch(grid,x,z))return;
    float w=swashWeight(x,z,south);
    if(w<=0.f)return;
    q.x=mixf(q.x,swashChannel(grid,x,z,0),w);
    q.y=mixf(q.y,swashChannel(grid,x,z,1),w);
    q.z=mixf(q.z,swashChannel(grid,x,z,2),w);
    q.w*=1.f-w;
}
OH_D float4 hydro(const float4 *grid,float x,float z){
    float4 shore=bank(grid,x);
    float4 flow=field(grid+HYDRO,x,z,shore);
    if(runupPatch(grid,x,z)){
        float w=swashWeight(x,z,shore.y);
        if(w>0.f){
            flow.x=mixf(flow.x,swashChannel(grid,x,z,4),w);
            flow.y=mixf(flow.y,swashChannel(grid,x,z,5),w);
            flow.z=mixf(flow.z,swashChannel(grid,x,z,3),w);
        }
    }
    return flow;
}
__host__ __device__ inline float period(int b){
    return b==0?127.f:b==1?26.71f:b==2?5.39f:1.073f;
}
OH_D float4 tile(const float4* data,int b,float x,float z){
    float u=x*(N/period(b)),v=z*(N/period(b));
    int i=__float2int_rd(u),j=__float2int_rd(v);
    float f=u-i,g=v-j;
    int i1=(i+1)&(N-1),j1=(j+1)&(N-1);
    i&=N-1;j&=N-1;
    const float4 *p=data+b*TILE;
    return blend(blend(p[j*N+i],p[j*N+i1],f),blend(p[j1*N+i],p[j1*N+i1],f),g);
}
// Low-frequency variation in fetch and surface films. Coordinates advect with flow.
OH_D float shelter(float x,float z,float d,float t){
    float a=x+.62f*t,b=z+.029f*t;
    float wind=.81f+.16f*sinf(.123f*a+.207f*b+1.3f*sinf(.082f*a))
                    +.09f*sinf(.28f*a-.521f*b+1.7f*sinf(.25f*b));
    return wind*(.29f+.71f*fade(d*.15f));
}
OH_D float grainHash(int i,int j){
    unsigned x=unsigned(i)*0x632be59bu ^ unsigned(j)*0x9e3779b9u;
    x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;x^=x>>16;
    return float(x>>8)*5.96046448e-8f;
}
OH_D float mottling(float u,float v){
    int x=__float2int_rd(u),z=__float2int_rd(v);
    float a=fade(u-x),b=fade(v-z);
    return mixf(mixf(grainHash(x,z),grainHash(x+1,z),a),
                mixf(grainHash(x,z+1),grainHash(x+1,z+1),a),b);
}
// Capillary contact correction around the two immersed Embassy floats.
// 18 blades with angular offset .23, radius 4.092 and hub at Y=3.76.
// The near-field model returns height and both derivatives in the same basis.
OH_D void contact(const float4* grid,float x,float z,float time,float pixel,float4& q){
    float a=x-grid[AREA].w;
    if(fabsf(a)>6.f||pixel>.14f)return;
    float b=z-grid[AREA+1].w;
    if(fabsf(b)>4.f)b=z-grid[AREA+2].w;
    if(fabsf(b)>4.f)return;
    float w=1.f-fade(pixel/.14f);
    #pragma unroll
    for(int j=0;j<2;++j){
        float X=a-(j==0?-.235894f:1.102377f);
        float Z=copysignf(fmaxf(fabsf(b)-1.1375f,0.f),b);
        float dx=copysignf(fmaxf(fabsf(X)-.050f,0.f),X);
        float d=sqrtf(dx*dx+Z*Z+1.e-8f);
        // Freshwater capillary length 2.7 mm. Average across unresolved footprints.
        float l=.00272f+.42f*pixel;
        float men=.0023f*expf(-d/l)*.00272f/l;
        float dh=-men/l;
        q.x+=men;q.y+=dh*dx/d;q.z+=dh*Z/d;
        // Pressure rise and slow beating as wind ripples wash up the
        // upstream side. The mean setup is bounded by U²/(2g).
        float upstream=fade((X+.055f)*10.f);
        float wipe=expf(-fabsf(X-.052f)*9.f-31.f*Z*Z);
        // Use the incoming spectral field to gate run-up. The contact is
        // excited by crests rather than continuously radiating phase rings.
        const float xTip=x-X,bTip=copysignf(1.1375f,b);
        float edgeZ=z-b+bTip;
        float4 forcing=tile(grid+AREA,1,xTip+.22f,z);
        float local=fade((forcing.x+.0018f)*215.f);
        float surge=mottling(2.76f*b+.8f*j,time*1.82f+1.5f*b);
        float pulse=.46f+.55f*local+.69f*surge;
        float setup=.0116f*w*upstream*wipe*pulse;
        q.x+=setup;
        q.y-=9.f*copysignf(1.f,X-.052f)*setup;
        q.z+=.0116f*w*upstream*wipe*.55f*forcing.z*204.f*local*(1.f-local)-62.f*Z*setup;
        float broken=fade((mottling(8.74f*b+2.1f*j,time*2.08f+surge)-.43f)*4.2f);
        q.w=sat(q.w+.069f*wipe*broken*local);
        float zz=b-bTip;
        if(fabsf(X)>1.95f||fabsf(zz)>1.17f)continue;
        // Tip eddies emit finite wave packets with individual wavelengths,
        // spreading and current drift. A deterministic launch window lets
        // dephased packets decay before the next emission takes their place.
        int label=17*j+(b>0?7:0)+(edgeZ>12.f?57:0);
        const float cycle=.419f;
        int latest=__float2int_rd(time/cycle);
        #pragma unroll 1
        for(int event=latest;event>=latest-3;--event){
            float pick=grainHash(event,label);
            float age=time-cycle*(event+.74f*pick);
            if(age<=0.f||age>=1.24f)continue;
            float k=19.f+45.f*grainHash(event,label+14);
            float om=sqrtf(9.81f*k+7.25e-5f*k*k*k);
            float cg=(9.81f+3.f*7.25e-5f*k*k)/(2.f*om);
            float xx=X+.073f+.39f*age;
            float dz=zz-.082f*(pick-.44f)*age;
            float r=sqrtf(xx*xx+dz*dz+.0016f);
            float width=.071f+.098f*age;
            float dist=r-.043f-cg*age;
            if(fabsf(dist)>3.f*width)continue;
            float amp=.00165f*(.43f+pick)*w*fade(9.f*age)*fade((1.24f-age)*2.1f)
                     *expf(-1.09f*age-.5f*dist*dist/(width*width))/(1.f+k*k*pixel*pixel);
            float sn,cs;sincosf(r*k-om*age+6.283185f*grainHash(event,label+81),&sn,&cs);
            float grad=amp*(k*cs-sn*dist/(width*width))/r;
            q.x+=amp*sn;q.y+=grad*xx;q.z+=grad*dz;
        }
    }
}
// Pulling boat in the director's yawl.h convention. Convert from (X,-Z,Y)
// into the exported world system. Stored track position uses v3 offsets.
struct Skiff {
    float longitudinal, transverse, fx,fz,speed,immersion;
};
OH_D Skiff skiffPosition(float4 track,float4 tilt,float x,float z){
    float sn,cs;sincosf(tilt.w,&sn,&cs);
    float dx=x-track.x-3.5f,dz=z-track.y-.81f;
    float along=dx*cs-dz*sn-.85f;
    float lateral=-dx*sn-dz*cs;
    float speed=(track.z+.62f)*cs-(track.w+.029f)*sn;
    float draft=.25f-tilt.x-along*tilt.y-lateral*tilt.z;
    return {along,lateral,cs,-sn,fminf(1.6f,fmaxf(0.f,speed)),draft};
}
// Young-Laplace rise in the plane normal to a wetted wall. Numerically
// invert the vertical-wall first integral in tangent half-angle coordinates.
// The narrowed amplitude preserves the leading area through a pixel filter.
OH_D float2 waterLip(float d,float pixel,float wetCos){
    constexpr float L=.00271853f;
    float width=L+.385f*pixel;
    float x=fabsf(d)/width;
    if(x>8.6f)return make_float2(0,0);
    float c0=sqrtf(.5f+.5f*sqrtf(1.f-wetCos*wetCos));
    float v0=sqrtf(1.f-c0*c0);
    float v=v0*expf(-x);
    #pragma unroll
    for(int j=0;j<2;++j){
        float c=sqrtf(1.f-v*v);
        float f=logf((v0*(1.f+c))/(v*(1.f+c0)))+2.f*(c0-c)-x;
        v=fmaxf(.35f*v,fminf(v0,v+f*v*c/(1.f-2.f*v*v)));
    }
    float alpha=L/width;
    return make_float2(2.f*L*v*alpha,-2.f*v*sqrtf(1.f-v*v)*alpha*alpha/(1.f-2.f*v*v));
}
// Solve the director's clinker-shell waterline at its current immersion.
// The longitudinal mould coordinate differs from X at the raked ends.
OH_D void skiffContact(Skiff b,float t,float pixel,float factor,float scale,float4& q){
    float x=b.longitudinal,z=b.transverse;
    if(x< -2.98f||x>3.39f||fabsf(z)>1.31f)return;
    float along=0.f,across=0.f;
    float a=x,L=.0f,h=0,rise=x>0?.21f:.1071f;
    #pragma unroll
    for(int i=0;i<3;++i){
        L=fminf(1.f,fmaxf(-1.f,a/2.71f));
        float t2=L*L,t4=t2*t2;
        h=sat((b.immersion+q.x-.078f*t2-rise*t4)/.744f);
        a=x+.18f*(1.f-h)*t4*L;
    }
    // Beam, derivative and outward unit normal of the immersed strake.
    if(fabsf(a)<2.71f){
        float e=x>0?2.2f:3.5f;
        float m=powf(fabsf(L),e);
        float h0=sqrtf(fmaxf(.0004f,h));
        float beam=.881f-.85f*m;
        float beamP=-.85f*e*m/(copysignf(fmaxf(.0001f,fabsf(L)),L)*2.71f);
        float hP=-(.156f*L+4.f*rise*L*L*L)/(2.71f*.744f);
        float dx=1.f-.18f*L*L*L*L*(5.f*(1.f-h)/2.71f-hP*L);
        float slope=(beamP*(.55f+.45f*h0)+beam*.225f*hP/h0)/dx;
        float inv=rsqrtf(1.f+slope*slope);
        float w=beam*(.55f+.45f*h0)+.023f;
        float d=(fabsf(z)-w)*inv;
        if(d>-.035f&&d<.28f){
            float side=copysignf(inv,z),nx=-slope*inv;
            float2 cap=waterLip(d,pixel,.804f);
            float strength=fade((2.71f-fabsf(a))*7.f);
            // Run-up on the forward quarter and a tapered slip toward the stern.
            float front=fade((x-.28f)*.52f);
            float wash=front*factor*.358f*expf(-fabsf(d)*11.1f);
            float grad=cap.y-11.1f*wash;
            q.x+=strength*(cap.x+wash);
            along+=strength*grad*nx;across+=strength*grad*side;
            float films=mottling(8.f*x+5.3f*t,17.2f*z+1.1f*t);
            float lip=fade((films-.51f)*4.2f)*expf(-fabsf(d-.013f)*29.f);
            q.w=sat(q.w+.056f*scale*lip*front*strength);
        }
    }
    // Immersed 34 mm hemp painter. A short oblique wake forms behind
    // the line even when the hull is barely overtaking the current.
    float wet=sat((.63f+.25f-b.immersion-q.x)/.84f);
    float X=x-(2.9f+.05f*wet),Z=z+.11f+.03f*wet;
    float r=sqrtf(X*X+Z*Z+1.e-7f);
    if(r<.64f){
        float2 cap=waterLip(r-.017f,pixel,.856f);
        float front=fade((X/r+.61f)*.69f);
        float setup=.19f*factor*front*expf(-44.f*fabsf(r-.017f));
        float grad=(cap.y-44.f*setup)/r;
        q.x+=cap.x+setup;along+=grad*X;across+=grad*Z;
        float k=31.f;
        float e=fabsf(Z)+.49f*X;
        float env=fade(-X*28.f)*(1.f-fade(r/.64f));
        float sheen=.092f*factor*env*expf(-124.f*e*e)/(1.f+k*k*pixel*pixel);
        float sn,cs;sincosf(k*e+.43f*sinf(12.f*t+9.f*X),&sn,&cs);
        float derivative=sheen*(k*cs-248.f*e*sn);
        along+=.49f*derivative;across+=copysignf(1.f,Z)*derivative;
        q.x+=sheen*sn;
    }
    q.y+=b.fx*along+b.fz*across;
    q.z+=b.fz*along-b.fx*across;
}
// Finite-source Kelvin components clustered around the cusp direction.
// The small positive solution of k*V^2*cos^2(theta) = g + sigma*k^2/rho
// fixes the gravity branch. Wind capillaries continue through the wake.
OH_D void bowWaves(const float4* grid,float x,float z,float t,float pixel,float4& q){
    if(t<13.f||t>27.f||pixel>.105f||grid[AREA+4].w!=1850.f)return;
    auto a=grid+AREA;
    float4 track=make_float4(a[64].w,a[65].w,a[66].w,a[67].w);
    if(fabsf(x-track.x)>9.5f||fabsf(z-track.y)>5.5f)return;
    float4 tilt=make_float4(a[68].w,a[69].w,a[70].w,a[71].w);
    Skiff b=skiffPosition(track,tilt,x,z);
    float tip=2.489f+.95f*(b.immersion-.22f);
    float s=b.longitudinal-tip,u=b.transverse;
    if(s< -7.3f||s>.95f||fabsf(u)>3.1f)return;
    float scale=fade((t-13.f)*.5f)*fade((27.f-t)*.5f)*(1.f-fade(pixel/.105f));
    float rel=b.speed, energy=.5f*rel*rel/9.81f;
    float factor=scale*energy*fade((b.immersion+.02f)*5.3f);
    skiffContact(b,t,pixel,factor,scale,q);
    float width=.135f+.082f*sat(-s);
    float ridge=s+.89f*fabsf(u);
    float crest=.49f*factor*expf(-ridge*ridge/(width*width)-2.87f*u*u);
    float along=-2.f*ridge*crest/(width*width);
    float cross=.89f*copysignf(1.f,u)*along-5.74f*u*crest;
    q.x+=crest;
    q.w=sat(q.w+crest*1.84f*fade((mottling(13.f*s+8.f*t,13.f*u)-.34f)*2.1f));
    float range=1.f-fade((-s-4.8f)*.4f);
    float spread=.19f-.17f*fminf(0.f,s);
    float dev=fabsf(u)+.342f*s;
    float env=range*fade((.26f-s)*4.f)*expf(.41f*s-.5f*dev*dev/(spread*spread));
    if(env>.002f&&rel>.24f){
        #pragma unroll
        for(int j=0;j<4;++j){
            float c=j==0?.974f:(j==1?.874f:(j==2?.806f:.701f));
            float tangent=sqrtf(1.f-c*c);
            float v=rel*rel*c*c,disc=v*v-4.f*9.81f*7.25e-5f;
            if(disc<=0.f)continue;
            float k=19.62f/(v+sqrtf(disc));
            float gain=.14f*factor*env*expf(-.00113f*k*k)/(1.f+k*k*pixel*pixel);
            float ph=k*(s*c+fabsf(u)*tangent)-.428f*j;
            float h,d;sincosf(ph,&h,&d);
            q.x+=gain*h;
            along+=gain*d*k*c;
            cross+=gain*d*k*tangent*copysignf(1.f,u);
        }
    }
    q.y+=b.fx*along+b.fz*cross;
    q.z+=b.fz*along-b.fx*cross;
}
// Laid-hemp water entry. The first pulse is carried out by separate group
// velocities, followed by the moving pressure and drag of submerged spans.
OH_D void lineWaves(const float4* grid,float x,float z,float t,float pixel,float4& q){
    if(t<19.f||t>60.f||pixel>.092f)return;
    const float4* a=grid+AREA;
    if(a[5].w!=1851.f)return;
    float age=t-a[72].w;
    if(age<0.f)return;
    float X=x-a[73].w,Z=z-a[74].w;
    if(fabsf(X)>8.f||fabsf(Z)>7.f)return;
    // The first 42 ms now immerse 0.19 m instead of 0.47 m.
    // Reserve the remaining impulse for the later moving bight.
    float power=.403f*(1.f-expf(-.192f*a[75].w));
    float f=(1.f-fade(pixel/.092f))*fade((4.3f-age)*.77f);
    // The first wet arc is a bent line, not a point emitter. Its
    // projected axis sets the earliest elongated rim. Spreading at the
    // packet group speed progressively circularizes the far crest.
    float settle=.23f*fade(age/.218f);
    float rx=X+.57f*age,rz=Z+.023f*age;
    float ax=a[138].w,az=a[139].w;
    float ratio=1.f;
    if(ax*ax+az*az>.75f){
        rx+=settle*(a[73].w-a[136].w);
        rz+=settle*(a[74].w-a[137].w);
        ratio=1.f-.35f*expf(-age*2.74f);
    }else{ax=0.f;az=0.f;}
    float along=rx*ax+rz*az,scale=ratio*ratio-1.f;
    float gx=rx+ax*scale*along,gz=rz+az*scale*along;
    float r=sqrtf(fmaxf(.0001f,rx*gx+rz*gz+.00021f));
    float vx=a[76].w,vz=a[77].w;
    float side=1.f+.26f*(vx*gx+vz*gz)*rsqrtf((vx*vx+vz*vz+.04f)*r*r);
    if(age<4.3f&&r<1.32f*age+.78f){
        // A collapsing cavity and an expanding rim, approximating the
        // unresolved initial cylinder impact below the 25 cm grid scale.
        float onset=fade(age/.035f);
        float e=r-.035f-.78f*age;
        float width=.045f+.126f*age;
        float rim=.025f*power*onset*f*side*expf(-4.35f*age-.5f*e*e/(width*width));
        float pit=.029f*power*onset*f*expf(-9.1f*age-141.f*r*r);
        float grad=282.f*pit-rim*e/(width*width*r);
        q.x+=rim-pit;q.y+=grad*gx;q.z+=grad*gz;
        float lather=fade((mottling(rx*39.f+age*1.8f,rz*52.f+age*3.2f)-.25f)*3.1f);
        float cross=rz*ax-rx*az;
        float mixing=expf(-.5f*along*along/(.024f+.028f*age)-.5f*cross*cross/(.002f+.024f*age));
        float air=.133f*onset*power*mixing*expf(-age*2.92f);
        float holes=fade((mottling(11.f*rx+2.f*age,16.f*rz-.82f*age)-.336f)*3.f);
        q.w=sat(q.w+(rim*11.f+air)*lather*holes);
        #pragma unroll 1
        for(int j=0;j<4;++j){
            float k=j==0?6.3f:j==1?13.5f:j==2?26.8f:53.6f;
            float omega=sqrtf(9.81f*k+7.25e-5f*k*k*k);
            float cg=(9.81f+3*7.25e-5f*k*k)/(2.f*omega);
            float width=.073f+.63f/k+(.092f+.42f/k)*age;
            float e=r-.052f-cg*age;
            if(fabsf(e)>3.4f*width)continue;
            float gain=j==0?.0129f:j==1?.0199f:j==2?.0147f:.0076f;
            float amp=gain*onset*f*side*power*rsqrtf(1.f+3.2f*r)
                      *expf(-age*(.44f+.0078f*k)-.5f*e*e/(width*width))/(1.f+.72f*k*k*pixel*pixel);
            float sn,cs;sincosf(k*(r-.028f)-omega*age+.29f*j,&sn,&cs);
            float grad=amp*(k*cs-sn*(e/(width*width)+1.6f/(1.f+3.2f*r)))/r;
            q.x+=amp*sn;q.y+=grad*gx;q.z+=grad*gz;
        }
    }
    // Three material age bands of entrained air and the collapsing
    // wake, advected from actual past crossings. Each ordinate holds
    // x, z, spreading radius and accumulated wet impulse respectively.
    if(age<1.28f && fabsf(X)<2.4f && fabsf(Z)<2.1f){
        #pragma unroll
        for(int j=140;j<152;j+=4){
            float gain=a[j+3].w;
            if(gain<=0.f)continue;
            float dx=x-a[j].w,dz=z-a[j+1].w,w=a[j+2].w;
            float r2=(dx*dx+dz*dz)/(w*w);
            if(r2>18.f)continue;
            float bloom=gain*f*expf(-.5f*r2)/(1.f+pixel*pixel/(w*w));
            // Zero integral over a plane. The paired trough and rim
            // displace equal volumes. Gradient is the exact derivative.
            float lift=.0036f*bloom;
            float grad=lift*(4.f-r2)/(w*w);
            q.x+=lift*(r2-2.f);q.y+=grad*dx;q.z+=grad*dz;
            float swirl=mottling(48.f*(x+.56f*t),67.f*(z+.02f*t));
            q.w=sat(q.w+.29f*bloom*fade((swirl-.19f)*1.46f));
        }
    }
    int n=min(4,int(a[82].w));
    #pragma unroll 1
    for(int j=0;j<n;++j){
        auto p=a+120+4*j;
        float dx=x-p[0].w,dz=z-p[1].w;
        float d=sqrtf(dx*dx+dz*dz+.000001f);
        if(d>.72f)continue;
        float2 cap=waterLip(d-a[78].w,pixel,.87f);
        float ux=p[2].w+.56f,uz=p[3].w+.017f;
        float speed=sqrtf(ux*ux+uz*uz+.01f);
        float directional=fade(.5f+.5f*(ux*dx+uz*dz)/(speed*d));
        float rise=(1.f-fade(pixel/.092f))*.014f*sat(speed*.94f)*directional*expf(-31.f*d);
        float grad=(cap.y-31.f*rise)/d;
        q.x+=cap.x+rise;q.y+=grad*dx;q.z+=grad*dz;
        q.w=sat(q.w+rise*10.f);
    }
}
// Outgoing packet following the near forefoot and the coupled axle.
// The carrier phase and the envelope travel at their distinct finite-depth
// gravity-wave speeds. Keep height and both slope components paired for
// geometric intersections, re-entry and reflection. SI world coordinates.
OH_D void ford54(float4& q,float dx,float dz,float age,float depth,
                   float k,float radius,float amp,float pixel){
    if(age<=0.f||age>=2.55f||pixel>.06f)return;
    dx+=.148f*age;dz+=.026f*age;
    float r=sqrtf(dx*dx+dz*dz+.000121f);
    if(r>radius+age*1.75f+.65f)return;
    float th=tanhf(k*depth);
    float omega=sqrtf(9.81f*k*th);
    float group=4.905f*(th+k*depth*(1.f-th*th))/omega;
    float w=.082f+1.76f/k+age*.103f, d=r-radius-age*group;
    if(fabsf(d)>3.8f*w)return;
    float v=amp*fade(age/.078f)*fade((2.55f-age)/.68f)
            *fade((.06f-pixel)/.04f)*expf(-age*.92f-.5f*d*d/(w*w))
            *rsqrtf(1.f+4.5f*r)/(1.f+.48f*k*k*pixel*pixel);
    float sn,cs;sincosf(k*(r-radius)-omega*age,&sn,&cs);
    float slope=v*(k*cs-sn*(d/(w*w)+2.25f/(1.f+4.5f*r)))/r;
    q.x+=v*sn;q.y+=slope*dx;q.z+=slope*dz;
}
// Short dispersive waves left unresolved by the 12.5 cm shoal solver.
// Event times are interpolated zero crossings of the actual hoof tracks.
OH_D void shoal(const float4* g,float x,float z,float t,float pixel,float4& q){
    if(pixel>.08f||x<548.f||x>573.f||z<355.f||z>376.f)return;
    const float4* info=g+AREA;
    float f=1.f-fade(pixel/.08f);
    // Each shallow finite-depth packet carries its own group velocity.
    // The lower frequencies propagate far enough to break the reflection
    // towards the observer after the actual foot is back on the bed.
    #pragma unroll 1
    for(int i=8;i<40;i+=4){
        float vy=info[i+3].w;
        if(vy==0)break;
        float age=t-info[i].w;
        if(age<0||age>=4.5f)continue;
        float a=x-info[i+1].w+.148f*age,b=z-info[i+2].w+.026f*age;
        float r=sqrtf(a*a+b*b+.0004f);
        if(r>age*1.55f+.65f)continue;
        float h0=hydro(g,info[i+1].w,info[i+2].w).z;
        float depth=fmaxf(.038f,h0-.017f*b-.005f*a);
        // Upstroke sheds a collar retaining roughly a third of
        // the re-entry energy. Scale by the local normal velocity.
        float initial=vy>0?vy:-.61f*vy;
        float env=f*initial*fade(age*24.f)*fade((4.5f-age)*2.f)*rsqrtf(1.f+6.f*r);
        // Azimuthal weight biases the displaced water along the advancing hoof.
        float angle=(.8f*a-.6f*b)/r;
        env*=1.f+(vy>0?.28f:-.17f)*angle;
        #pragma unroll 1
        for(int mode=0;mode<4;++mode){
            float k=mode==0?6.9f:mode==1?13.8f:mode==2?26.3f:48.5f;
            float th=tanhf(k*depth),free=9.81f*k+7.25e-5f*k*k*k;
            float omega=sqrtf(free*th);
            float cg=((9.81f+3.f*7.25e-5f*k*k)*th+free*depth*(1.f-th*th))/(2.f*omega);
            float width=(.071f+1.27f/k)+(.056f+1.25f/k)*age;
            float dist=r-.064f-cg*age;
            if(fabsf(dist)>3.3f*width)continue;
            float phase=k*(r-.064f)-omega*age+(vy<0?3.14159265f:0);
            float height=mode==0?.0094f:mode==1?.0136f:mode==2?.0091f:.0044f;
            float amp=env*height*expf(-age*(.275f+.008f*k)-.5f*dist*dist/(width*width))
                     /(1.f+.46f*k*k*pixel*pixel);
            float sn,cs;sincosf(phase,&sn,&cs);
            float grad=amp*(k*cs-sn*(dist/(width*width)+3.f/(1.f+6.f*r)))/r;
            q.x+=amp*sn;q.y+=grad*a;q.z+=grad*b;
            if(mode==3&&vy>0)q.w=sat(q.w+amp*27.f*expf(-4.1f*age));
        }
        // The faster, broad displacement front outlives the small
        // existing capillary rings. Match the downward crossing only.
        if(vy>0.f && info[i].w>55.f){
            float dx=x-info[i+1].w,dz=z-info[i+2].w;
            ford54(q,dx,dz,age,h0,10.7f,.089f,.022f*vy,pixel);
            ford54(q,dx,dz,age-.041f,h0,22.6f,.093f,.014f*vy,pixel);
            // The heel comes to rest farther forward, on the submerged bed.
            ford54(q,x-info[44].w,z-info[46].w,t-55.67f,h0,16.f,.063f,.0051f,pixel);
        }
        // A second impulse follows the sole across the free surface.
        // The ankle continues down for ~0.38 seconds. Its displaced
        // water overtakes the capillary collar on the outward run.
        // Axisymmetric leading pulse, with a volume-balancing trough.
        // C^1 switch reconstructs the velocity of that short downstroke.
        if(vy>0.f && age>.048f && r<1.84f && age<2.65f){
           float u=age-.048f,th=tanhf(11.8f*depth);
           float speed=sqrtf(.8314f*th);
           float dr=r-.079f-speed*u, w=.054f+.047f*u;
           if(fabsf(dr)<3.76f*w){
              float x0=dr/w, xx=x0*x0;
              float scale=env*.0191f*fade(u/.148f)*fade((2.65f-age)*2.f)
                         *expf(-.81f*u-.5f*xx)/(1.f+pixel*pixel/(w*w));
              float value=scale*(1.f-xx);
              float deriv=(scale*((xx-3.f)*x0/w)-3.f*value/(1.f+6.f*r))/r;
              q.x+=value;q.y+=deriv*a;q.z+=deriv*b;
           }
        }
    }
    // The submerged fetlock continues to interrupt local flow while
    // weight-bearing, including the stationary end of the shot.
    #pragma unroll
    for(int i=40;i<56;i+=4){
        float y=info[i+1].w;
        if(y>.014f)continue;
        float x0=x-info[i].w,z0=z-info[i+2].w;
        float r=sqrtf(x0*x0+z0*z0+1.e-8f);
        if(r>.59f)continue;
        float radius=.043f+.036f*expf(17.f*fminf(y,0.f));
        float edge=r-radius;
        float wet=fade((.014f-y)*48.f);
        float front=.72f+.28f*x0/r;
        float l=.00272f+.38f*pixel;
        float men=.00246f*wet*expf(-fabsf(edge)/l)*.00272f/l;
        float surge=.0031f*f*wet*front*(1.f+.62f*fabsf(info[i+3].w))
                    *expf(-fabsf(edge)*16.f);
        float grad=-copysignf((men/l+16.f*surge)/r,edge);
        q.x+=men+surge;q.y+=grad*x0;q.z+=grad*z0;
        // Oscillating pressure line on the upstream face. D is the
        // actual immersed diameter. The alternating eddies depart
        // at Strouhal 0.19 in the local 0.15 m/s near-shore flow.
        float side=(.9849f*z0-.1736f*x0)/r;
        float k=35.18f,omega=6.283185f*.19f*.1503f/(2.f*radius);
        float sn,cs;sincosf(k*edge-omega*t+1.72f*(i-40),&sn,&cs);
        float screen=expf(-5.47f*fabsf(edge))*fade((.59f-r)*7.4f);
        float pressure=.00317f*f*wet*screen*(.73f-.42f*x0/r+.24f*side);
        float dp=pressure*(k*cs-copysignf(5.47f,edge)*sn)/r;
        q.x+=pressure*sn;q.y+=dp*x0;q.z+=dp*z0;
    }
    // A narrow compressed bow ridge ahead of each rolling cart wheel.
    for(int k=56;k<64;k+=4){
        float y=info[k+1].w;
        if(y>=0)continue;
        float dx=x-info[k].w,dz=z-info[k+2].w;
        float a=.8f*dx-.6f*dz-sqrtf(fmaxf(0.f,-1.42f*y-y*y));
        float b=.6f*dx+.8f*dz;
        float u=a+.63f*fabsf(b);
        float h=.009f*f*fade(-y*24.f)*fade((16.f-t)*.5f)*expf(-55.f*u*u-6.f*b*b);
        float da=-110.f*u*h,db=.63f*copysignf(1.f,b)*da-12.f*b*h;
        q.x+=h;q.y+=.8f*da+.6f*db;q.z+=-.6f*da+.8f*db;
        // At rest the upstream and downstream intersection of the
        // iron tire with the current both scatter the incoming ripples.
        float along=.8f*dx-.6f*dz;
        // At this distance a wave from the foot cannot reach the wheel
        // during the shot. The shafts transmit the weight shift instead.
        // Excite both tire/water intersections in counterphase as the
        // submerged rim rocks, with a smaller return after the plant.
        if(t>55.358f&&t<58.32f&&fabsf(along)<3.7f&&fabsf(b)<3.2f){
            float lever=sqrtf(fmaxf(.0001f,-1.426f*y-y*y));
            float load=k==60?.0049f:.0031f;
            #pragma unroll
            for(int j=-1;j<=1;j+=2){
                float rx=dx-.8f*j*lever,rz=dz+.6f*j*lever;
                ford54(q,rx,rz,t-55.358f,-y,18.3f,.027f,j*load,pixel);
                ford54(q,rx,rz,t-55.733f,-y,14.8f,.034f,-.82f*j*load,pixel);
            }
        }
        if(t>15.f&&fabsf(along)<1.02f&&fabsf(b)<.64f){
           float arm=sqrtf(fmaxf(.0001f,-1.426f*y-y*y));
           float delta=fabsf(along)-arm;
           float dist=sqrtf(delta*delta+b*b+.000051f);
           float phase=28.53f*dist-4.34f*t+1.41f*k+.94f*along;
           float sn,cs;sincosf(phase,&sn,&cs);
           float env=.00345f*f*fade(-y*18.f)*fade(t-15.f)*expf(-5.9f*dist);
           float grad=env*(28.53f*cs-5.9f*sn)/dist;
           float ds=grad*delta*copysignf(1.f,along)+.94f*env*cs;
           q.x+=env*sn;q.y+=.8f*ds+.6f*grad*b;q.z+=-.6f*ds+.8f*grad*b;
        }
    }
}
// Wave packets radiated by successive blade entries. The capillary-gravity
// dispersion relation governs phase and group velocity independently.
OH_D void paddleTrain(const float4* grid,float x,float z,float t,float pixel,float4& q){
    if(grid[AREA].w<1.e5f||x<13.f||x>36.f)return;
    float Z=z-grid[AREA+1].w;
    if(fabsf(Z)>6.f)Z=z-grid[AREA+2].w;
    if(fabsf(Z)>6.f)return;
    const float step=1.f/3.6f;
    // At first touch R=4.092, tangential offset=.119, H=3.76.
    // The outer centre edge reaches the plane 0.6485153 of the way
    // through a blade cycle at X=31.118958, before full immersion.
    float cycle=3.6f*t-.648515255f;
    float last=(cycle-floorf(cycle))*step;
    for(int j=0;j<14;++j){
        float age=last+j*step;
        float X=x-31.118958f+1.23f*age;
        float dz=Z-copysignf(fminf(fabsf(Z),1.11f),Z);
        float r=sqrtf(X*X+dz*dz+.0036f);
        if(r>age*1.32f+1.1f)continue;
        for(int b=0;b<3;++b){
            float k=b==0?5.7f:b==1?16.f:49.f;
            float om=sqrtf(9.81f*k+7.25e-5f*k*k*k);
            float cg=(9.81f+3*7.25e-5f*k*k)/(2.f*om);
            float width=.195f+.22f*age;
            float e=r-cg*age;
            float strength=.028f*fade(age*16.f)*expf(-age*.86f-.5f*e*e/(width*width));
            float amp=strength*(5.7f/k)/(1.f+k*k*pixel*pixel);
            float sn,cs;sincosf(k*r-om*age+.32f*Z,&sn,&cs);
            float grad=amp*(k*cs-sn*e/(width*width))/r;
            q.x+=amp*sn;q.y+=grad*X;q.z+=grad*dz+.32f*amp*cs;
        }
    }
}
// Sparse-in-world 25 cm signed-distance bands around the moored fleet.
// Positive x component on the river side, yz hold the outward gradient,
// w stores the slowly receding maximum wetting level in world metres.
OH_D float4 hullBand(const float4* grid,float x,float z){
    if(!grid||grid[AREA+3].w!=1848.f)return make_float4(4,0,0,0);
    float u=(x+750.f)*4.f,v=(z+22.f)*4.f;
    if(u>=0&&v>=0&&u<4799&&v<399)
        return rect(grid+HULL,int(u),int(v),4800,u-int(u),v-int(v));
    float origin=grid[AREA+6].w;
    bool surveyed=origin>=350.f&&origin<=560.f;
    u=(x-(surveyed?origin:536.f))*4.f;
    v=(z-(surveyed?grid[AREA+7].w:-224.f))*4.f;
    if(u>=0&&v>=0&&u<1535&&v<1087)
        return rect(grid+EAST,int(u),int(v),1536,u-int(u),v-int(v));
    return make_float4(4,0,0,0);
}
OH_D void hullWaves(const float4* grid,float x,float z,float t,float pixel,float4& q){
    if(pixel>.16f)return;
    if(grid[AREA].w>1.e5f&&fabsf(x-29.5f)<2.71f&&fabsf(fabsf(z-12.f)-5.88f)<1.56f)return;
    float4 edge=hullBand(grid,x,z);
    float d=edge.x;
    if(d<-.06f||d>1.6f)return;
    float len=rsqrtf(edge.y*edge.y+edge.z*edge.z+1.e-6f);
    float nx=edge.y*len,nz=edge.z*len;
    float a=.00272f+.53f*pixel;
    float men=.0027f*expf(-fabsf(d)/a)*.00272f/a;
    q.x+=men;q.y-=nx*men/a;q.z-=nz*men/a;
    // Reflected packets return shoreward components at the face normal.
    float env=(1.f-fade(pixel/.16f))*(1.f-fade(fabsf(d)/1.6f));
    float4 h=tile(grid+AREA,1,x-2.f*d*nx,z-2.f*d*nz);
    float proj=h.y*nx+h.z*nz;
    q.x+=env*.46f*h.x;
    q.y+=env*.46f*(h.y-2.f*proj*nx);
    q.z+=env*.46f*(h.z-2.f*proj*nz);
    float4 v=hydro(grid,x,z);
    float u=x-v.x*.45f*t,b=z-v.y*.45f*t;
    float swirl=mottling(u*2.1f,b*2.4f);
    float patches=fade((mottling(u*7.f+swirl,b*10.f-swirl)-.47f)*4.6f);
    float bubbles=fade((mottling(u*52.f,b*73.f)-.38f)*4.8f);
    float line=expf(-fabsf(d-.051f*swirl)*16.f);
    q.w=sat(q.w+.095f*env*line*patches*bubbles*swirl);
}
OH_D float4 surface(const float4* grid,float x,float z,float t,float footprint_m){
    float4 k=bank(grid,x);
    float d=fminf(z-k.x,k.y-z);
    float4 q=field(grid,x,z,k);
    float amp=shelter(x,z,d,t);
    float f=1.f-fade((footprint_m-.28f)*.44f);
    q.y*=f;q.z*=f;
    #pragma unroll
    for(int b=1;b<BANDS;++b){
        float w=1.f-fade(footprint_m*(33.f/period(b)));
        if(w>.001f){
            float4 a=tile(grid+AREA,b,x,z);
            float gain=amp*w;
            q.x+=gain*a.x;q.y+=gain*a.y;q.z+=gain*a.z;
        }
    }
    hullWaves(grid,x,z,t,footprint_m,q);
    contact(grid,x,z,t,footprint_m,q);
    shoal(grid,x,z,t,footprint_m,q);
    paddleTrain(grid,x,z,t,footprint_m,q);
    bowWaves(grid,x,z,t,footprint_m,q);
    lineWaves(grid,x,z,t,footprint_m,q);
    filmWave(grid,x,z,k.y,q);
    return q;
}
// Apply after the timber material lookup. This does not overwrite authored
// seams or fasteners. Moisture lowers diffuse return and narrows the lobe.
OH_D void wetWood(const float4* grid,float3 p,float3 normal,float t,float pixel,
                  float3& base,float& rough){
    if(!grid||p.y>.65f||p.y<-.4f)return;
    float4 edge=hullBand(grid,p.x,p.z);
    float4 h=surface(grid,p.x,p.z,t,pixel);
    float crest=fmaxf(h.x,edge.w);
    float shaft=p.x-grid[AREA].w;
    float paddle=fade((1.64f-fabsf(shaft))*2.75f)*
                 fade((1.42f-fminf(fabsf(p.z-grid[AREA+1].w),fabsf(p.z-grid[AREA+2].w)))*6.f);
    float u=p.x+.476f*p.z, y=p.y;
    float coarse=mottling(1.64f*u,1.11f*p.z+.8f);
    float drip=mottling(u*22.1f,3.2f*y+coarse*1.63f);
    float broken=mottling(u*8.3f+1.21f*coarse,y*23.7f+.45f*drip);
    float detail=1.f-fade(pixel*35.f);
    float fibre=mixf(.5f,mottling(u*13.1f+coarse*2.1f,y*214.f+broken*2.72f),detail);
    float fine=mixf(.5f,mottling(u*171.f+1.3f*fibre,y*124.f),detail);
    float runup=.048f+.126f*coarse+.04f*broken+.04f*(drip-.5f)+.023f*(fine-.5f);
    float tall=.18f*drip*drip*drip*broken;
    float endgrain=paddle*fade((fabsf(normal.z)-.2f)*2.f);
    float soak=paddle*(.061f+.098f*broken+.04f*drip)+endgrain*(.083f+.052f*fine);
    runup+=soak;
    crest+=.017f*paddle;
    float elevation=p.y-crest;
    float diffuse=1.f-fade((elevation-.022f)/(runup+tall+.01f));
    float film=1.f-fade((p.y-h.x-.002f)/(.027f+.038f*fibre+pixel));
    float water=1.f-fade((elevation-.01f)/(.038f+.025f*drip+pixel));
    float stain=.24f*fade((broken+.41f*coarse+.16f*fine-.52f)*2.4f)
                *(1.f-fade((elevation-.035f)/(.09f+.15f*coarse+.02f*fibre)));
    float algae=stain*fade((drip+.33f*fibre-.36f)*1.76f);
    float silt=fade((fine+.56f*fibre-.91f)*3.7f)*
               expf(-fabsf(elevation-.032f-.036f*coarse-.013f*broken)*34.f);
    float attenuation=(1.f-.43f*diffuse)*(1.f-.19f*water)*(1.f-.15f*film);
    float texture=1.f+(.34f*(fibre-.5f)+.18f*(fine-.5f))*diffuse;
    // Exposed end grain absorbs water well above the instantaneous edge.
    float absorbed=endgrain*diffuse*(.31f+.28f*fibre+.17f*drip);
    float k=attenuation*texture*(1.f-absorbed);
    base.x=mixf(base.x*k,.034f,algae)+.023f*silt;
    base.y=mixf(base.y*k,.042f,algae)+.016f*silt;
    base.z=mixf(base.z*k,.011f,algae)+.006f*silt;
    float coat=sat((.49f*diffuse+.47f*water+.34f*film)*(.82f+.18f*drip));
    float glisten=fade((fine+.7f*broken-.54f)*2.4f)*film;
    coat=sat(coat+.25f*glisten);
    float lip=.009f*film*(.14f+.86f*fine)*fade((broken+.4f*drip-.25f)*2.2f);
    base.x+=lip;base.y+=lip*.89f;base.z+=lip*.68f;
    rough=mixf(rough,.085f+.14f*fibre+.055f*fabsf(normal.y),coat);
}
OH_D float3 normal(float4 q){
    float s=rsqrtf(1.f+q.y*q.y+q.z*q.z);
    return make_float3(-s*q.y,s,-s*q.z);
}
OH_D bool intersect(const float4 *grid,float3 eye,float3 ray,float t,float angular,
                    float& distance,float4& sample) {
    if(ray.y>=-1.e-6f||eye.y<=0.f) return false;
    float s=-eye.y/ray.y;
    // Near the horizon several crests can lie on the same ray. Advance
    // from above with a ceiling on the assumed front-face slope, reducing
    // the step in proportion to the current vertical gap. A fixed march
    // misses the first root when two crossings fall between samples.
    float bound=grid[AREA].w>1.e5f?.46f:.15f;
    float nearS=fmaxf(.0001f,(bound-eye.y)/ray.y);
    float farS=(-bound-eye.y)/ray.y;
    bool bracket=ray.y>-.183f&&s<170.f;
    if(!bracket){
        // A clamped Newton update removes the high-frequency phase error
        // that simple projection onto the previous height introduces.
        #pragma unroll 1
        for(int j=0;j<4;++j){
            float4 h=surface(grid,eye.x+s*ray.x,eye.z+s*ray.z,t,s*angular);
            float gap=eye.y+s*ray.y-h.x;
            if(fabsf(gap)<.000008f)break;
            float den=fmaxf(-.62f*ray.y,h.y*ray.x+h.z*ray.z-ray.y);
            s=fminf(farS,fmaxf(nearS,s+gap/den));
        }
    }else{
        float a=nearS,fa=.3f,b=a,fb=0;
        float maxStep=fmaxf(.08f,(farS-nearS)*.085f);
        #pragma unroll 1
        for(int i=0;i<64;++i){
            float4 q=surface(grid,eye.x+b*ray.x,eye.z+b*ray.z,t,b*angular);
            fb=eye.y+b*ray.y-q.x;
            if(fb<=0.f||b>=farS)break;
            a=b;fa=fb;
            float ramp=1.f-fade((fb-.002f)*43.f);
            float tolerance=.072f+.055f*ramp;
            float step=fb/(tolerance-ray.y);
            b=fminf(farS,b+fminf(maxStep,fmaxf(step,fmaxf(.001f,b*angular*.42f))));
        }
        // Refine a bracket by safeguarded interpolation. Rare shallow rays
        // exhausting the march budget retain a bounded forward search.
        if(fb>0){
            for(int j=0;j<24;++j){
                b=fminf(farS,b+maxStep*.5f);
                float4 q=surface(grid,eye.x+b*ray.x,eye.z+b*ray.z,t,b*angular);
                fb=eye.y+b*ray.y-q.x;
                if(fb<=0.f)break;
                a=b;fa=fb;
            }
        }
        s=b;
        #pragma unroll 1
        for(int j=0;j<5;++j){
            if(b-a<=fmaxf(.00001f,b*angular*.024f))break;
            float w=fminf(.92f,fmaxf(.08f,fa/fmaxf(1.e-9f,fa-fb)));
            s=mixf(a,b,w);
            float4 h=surface(grid,eye.x+s*ray.x,eye.z+s*ray.z,t,s*angular);
            float g=eye.y+s*ray.y-h.x;
            if(fabsf(g)<.000002f)break;
            if(g>0){a=s;fa=g;}else{b=s;fb=g;}
        }
    }
    float x=eye.x+s*ray.x,z=eye.z+s*ray.z;
    float4 k=bank(grid,x);
    if(x< -768.f||x>2559.75f||z<k.x-.25f)return false;
    if(runupPatch(grid,x,z)&&swashWeight(x,z,k.y)>.5f){
        if(swashChannel(grid,x,z,3)<.00019f)return false;
    }else if(z>k.y+.4f)return false;
    distance=s;sample=surface(grid,x,z,t,s*angular);
    return true;
}
OH_D float fresnel(float cosi){
    const float n=1.333f;
    float c=sat(cosi),a=sqrtf(1.f-(1.f-c*c)/(n*n));
    float rs=(c-n*a)/(c+n*a),rp=(n*c-a)/(n*c+a);
    return .5f*(rs*rs+rp*rp);
}
// Unpolarized single-particle phase PDF per steradian
OH_D float hg(float c,float g){
    float v=1.f+g*g-2.f*g*c;
    return .07957747155f*(1.f-g*g)*rsqrtf(v)/v;
}
// Depth-average concentration from the flow solver split into two strata.
// Depth-integrated mass is conserved. Finer particles stay in suspension,
// coarser material enriches a finite near-bed layer, even under a thin shoal.
struct Strata {float upper,lower,clear,rich;};
OH_D Strata column(float depth,float turbidity){
    float h=fmaxf(.001f,depth),c=fmaxf(.1f,turbidity);
    float b=fminf(.28f*h,.412f);
    float extra=.62f*fade(h*2.7f);
    return {h-b,b,c*(1.f-extra*b/(h-b)),c*(1.f+extra)};
}
struct Flux {float direct,multiple,beamT,diffuseT;};
OH_D Flux fluxes(float a,float b,float path,float mu,float phase){
    constexpr float mu0=.8278f,g=.87f;
    float extinction=a+b;
    float tr=expf(-path*extinction);
    float single=3.14159265f*phase*b/(extinction*(mu+mu0))*(1.f-tr);
    float bp=b*(1.f-g),K=sqrtf(3.f*a*(a+bp));
    float omega=bp/(a+bp);
    float root=sqrtf(1.f-omega);
    float diffuse=(1.f-root)/(1.f+root);
    float trans=expf(-K*path);
    return {single,.48f*omega*diffuse*(1.f-trans),tr,trans};
}
// HG single scattering attenuates along both refracted paths with true
// extinction. Higher orders and the Lambertian bed use reduced scattering.
OH_D float layer(float waterA,float mineralA,float mineralB,float mu,float phase,
                 Strata s,float bottom){
    float path=1.f/.8278f+1.f/mu;
    Flux top=fluxes(waterA+mineralA*s.clear,mineralB*s.clear,path*s.upper,mu,phase);
    Flux bed=fluxes(waterA+mineralA*s.rich,mineralB*s.rich,path*s.lower,mu,phase);
    float direct=top.direct+top.beamT*bed.direct;
    float diffuse=top.multiple+top.diffuseT*(bed.multiple+bed.diffuseT*bottom);
    return .54f*(direct+diffuse);
}
OH_D float greenAttenuation(float c){
    float a=.12f+.44f*c,b=.13f*5.27f*c;
    return sqrtf(3.f*a*(a+b));
}
// Invert the layered optical depth CDF in the green band. Unscattered
// paths end at the bed. d travels from the eye and l points to the sun.
OH_D float3 shadowOrigin(float3 p,float3 d,float3 l,float depth,float s,float u){
    constexpr float n=1.333f;
    float mv=sqrtf(1.f-(1.f-d.y*d.y)/(n*n));
    float ml=sqrtf(1.f-(1.f-l.y*l.y)/(n*n));
    Strata layers=column(depth,s);
    float optical=-logf(fmaxf(1.e-7f,1.f-u))/(1.f/ml+1.f/mv);
    float top=greenAttenuation(layers.clear);
    float h=fminf(layers.upper,optical/top);
    if(optical>layers.upper*top)
        h+=fminf(layers.lower,(optical-layers.upper*top)/greenAttenuation(layers.rich));
    return make_float3(p.x+(d.x/mv+l.x/ml)*(h/n),p.y+.001f,p.z+(d.z/mv+l.z/ml)*(h/n));
}
OH_D float3 transport(float depth,float turbidity,float cosi,float sunCos,float3 incident){
    float c=sat(cosi),mu=sqrtf(1.f-(1.f-c*c)/(1.333f*1.333f));
    float phase=hg(fminf(1.f,fmaxf(-1.f,-(sunCos-.663665f*c)/1.776889f-.8278f*mu)),.87f);
    Strata s=column(depth,turbidity);
    return make_float3(incident.x*layer(.43f,.19f,5.75f,mu,phase,s,.295f),
                       incident.y*layer(.12f,.44f,5.27f,mu,phase,s,.214f),
                       incident.z*layer(.19f,1.18f,4.72f,mu,phase,s,.126f));
}
OH_D float3 body(const float4* grid,float x,float z,float cosi,float sunCos,float3 incident){
    float4 h=hydro(grid,x,z);
    return transport(h.z,h.w,cosi,sunCos,incident);
}
OH_D float3 body(float x,float z,float cosi,float sunCos,float3 incident){
    float h=fmaxf(.01f,fminf(3.6f,fminf(.31f*z,(457.f-z)*.052f)));
    return transport(h,1.f+.72f*expf(-h),cosi,sunCos,incident);
}
#undef OH_D
}
