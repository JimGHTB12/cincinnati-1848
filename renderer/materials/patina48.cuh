#pragma once
#include "frontages.cuh"
#if defined(__CUDACC__)
#define PAT48 static __host__ __device__ __noinline__
#else
#define PAT48 static inline
#endif
namespace mat1848 {
// Metric profiles shared with terrain_levee and the Kentucky cart's contact solver.
M48 float road48(float3 P){
    float d=fmaxf(0.f,-P.z);
    if(P.z<0.f)return .15f*fminf(76.f,d)+.065f*fminf(fmaxf(d-76.f,0.f),64.f)+.03f*fmaxf(0.f,d-140.f);
    if(P.x>530.f&&P.x<594.f&&P.z>335.f){
        float a=P.x-(P.x<560.f?410.f:560.f);
        float bank=P.x<560.f?410.f+a*(-.2178744f+a*(-.0004720006f+a*6.81829e-7f)):
            369.f+a*(-.3134511f+a*(-.000321464f-a*1.50961e-7f));
        return .052f*(P.z-bank);
    }
    return 0.f;
}
// Body-fixed coordinates. Individual yarns hand off to the integrated slope
// variance as soon as their period falls below the projected pixel footprint.
PAT48 Surface handloom48(Surface s,Plane q,float fp,unsigned key,int type,float edge){
    bool wool=type==21,black=type==10;
    float x=q.x,y=q.y;
    float broad=grain(x,y,4.07f,fp,key+31);
    float fleck=grain(x,y,46.3f,fp,key+7);
    float crease=grain(.41f*x,y,12.6f,fp,key+12);
    float slub=grain(1.8f*x,.27f*y,61.f,fp,key+143);
    float pitch=black?.00088f:wool?.00069f:.00054f;
    float diag=resolved(fp,pitch*2.83f);
    float u=(x+.00083f*broad+.00014f*fleck)/pitch;
    float v=(y-.00091f*crease)/(.928f*pitch);
    float cross=diag*cosf(1.5707963f*(u-v));
    float cov=resolved(fp,pitch),warp=cov*(1.f+.72f*cross),weft=cov*(1.f-.72f*cross);
    float ridges=warp*cosf(6.2831853f*u)+weft*cosf(6.2831853f*v);
    float thread=grain(x,y,546.f,fp,key+623u);
    float worn=ramp(-.16f,.61f,.65f*broad+.6f*crease+.29f*slub+.31f*fleck);
    float tint=sat(.038f+.24f*worn+.17f*edge);
    float greyY=luma(s.albedo);
    float3 fade=mul(rgb(1.14f,1.014f,.871f),grey(greyY*(1.27f+.29f*edge)+.006f));
    s.albedo=blend(s.albedo,fade,tint);
    float lift=.187f*broad+.133f*crease+.113f*slub+.095f*fleck+.097f*cross+.082f*ridges+.134f*thread;
    s.albedo=clamp3(scale(s.albedo,1.f+lift));
    float lint=ramp(.28f,.63f,thread+.38f*slub+.19f*fleck)*resolved(fp,.0038f);
    if(black)s.albedo=add(s.albedo,grey(.0014f+.0027f*worn+.0084f*lint+.0029f*edge));
    s.normal=bump(s.normal,q,.118f*warp*sinf(6.2831853f*u)+.063f*slub+.033f*fleck+.044f*cross,
                            .131f*weft*sinf(6.2831853f*v)+.052f*thread+.037f*crease-.044f*cross);
    s.height+=.000068f*(.67f*ridges+cross+thread);
    s.roughness=fminf(.975f,fmaxf(.53f,s.roughness+.096f*crease+.083f*fleck-.081f*worn+.052f*(1.f-cov)));
    return s;
}
PAT48 Surface costume(int k,float3 P,float3 N,float3 base,float fp,unsigned seed){
    Surface s=costume(k,N,base);
    if(k!=21&&k!=22)return s;  // coat fibre, leather and varnish have separate charts
    float above=P.y-road48(P);
    float hem=ramp(.39f,.037f,above)*ramp(-.16f,.015f,above);
    float ground=sat(hem*(.73f+.19f*N.y)+.06f*ramp(.74f,.18f,above));
    float chalk=ramp(.08f,.98f,N.y)*(.51f+.23f*dice(k,8,seed));
    s.albedo=blend(s.albedo,grey(luma(base)*1.26f+.005f),.154f*chalk);
    s.albedo=mul(s.albedo,rgb(1.f-.31f*ground,1.f-.41f*ground,1.f-.48f*ground));
    s.roughness=sat(s.roughness+.064f*ground+.035f*resolved(fp,.0014f));
    return s;
}
PAT48 Surface sailcloth48(float3 P,float3 N,float3 V,float3 base,float fp,unsigned key,bool black){
    Plane q=plane(P,N);
    if(black){
        float dx=P.x-291.1f,dz=P.z-510.6f;
        float3 u=rgb(.892016f,0.f,-.452004f),along=rgb(.452004f,0.f,.892016f);
        float side=.892016f*dx-.452004f*dz;
        float drop=P.y-20.f;
        q.u=along;q.x=.452004f*dx+.892016f*dz;
        q.v=fabsf(N.y)>.68f?u:rgb(0,side<0?1.f:-1.f,0);
        q.y=fabsf(N.y)>.68f?side:copysignf(.159f+(.13f-drop),side);
    }
    Surface s=plain(N,base);
    s.roughness=black?.862f:.826f;s.f0=grey(black?.0185f:.0245f);
    float dust=sat(.52f*N.y+.28f+.74f*grain(q.x,q.y,7.84f,fp,key+198u));
    if(black){
        float silk=pow5(1.f-sat(fabsf(dp(N,V))));
        s.albedo=add(scale(base,.82f+.26f*dust),grey(.00094f+.0031f*dust+.011f*silk));
        s.f0=grey(.0114f+.014f*silk);
    }else{
        float wash=grain(q.x,.16f*q.y,14.f,fp,key+431u);
        float stain=ramp(.044f,.49f,wash+.48f*grain(q.x,q.y,2.41f,fp,key+112u));
        s.albedo=mul(base,rgb(.953f-.137f*stain,.936f-.184f*stain,.895f-.218f*stain));
    }
    return handloom48(s,q,fp,key+1131u,black?10:22,dust);
}
// Locate the receiving wall in oriented parcel space. The low courses take
// grade from the building, so side and rear walls follow the surveyed base.
struct Encounter48 {float above,across,pitch,top,exposed,side;unsigned key;};
PAT48 Encounter48 lookup48(float3 P,float3 N,unsigned k){
    unsigned j=(unsigned(int(floorf(P.x*.0625f)))*73856093u ^ unsigned(int(floorf(P.z*.0625f)))*19349663u)&4095u;
    float best=1.37f;
    Encounter48 hit={P.y-road48(P),fabsf(N.x)>fabsf(N.z)?P.z:P.x,2.29f,10.2f,0.f,0.f,k};
    #pragma unroll 1
    for(unsigned n=slots48[j];n<slots48[j+1];++n){
        unsigned i=addresses48[n];const Front48& a=parcels48[i];
        float dx=P.x-a.x,dz=P.z-a.z;
        float nx=a.nx/32000.f,nz=a.nz/32000.f;
        float u=dx*nz-dz*nx,v=dx*nx+dz*nz;
        float w=a.w/512.f,d=a.d/512.f;
        float du=fabsf(u)-w,dv=fabsf(v)-d;
        float clearance=fmaxf(du,dv),height=P.y-a.grade/128.f;
        if(height< -1.28f||height>8.8f+4.29f*a.floors)continue;
        float delta=fabsf(clearance);
        if(delta>best)continue;
        bool side=du>dv;
        float size=side?d:w;
        hit.above=height;
        hit.across=(side?v:u)+size;
        hit.pitch=2.f*size/fmaxf(1.f,side?floorf(size*.756f+.5f):float(a.bays));
        hit.top=.48f+3.39f*a.floors;
        hit.exposed=ramp(1.31f,.55f,delta);hit.key=avalanche(i+1321u);hit.side=side?1.f:0.f;
        best=delta;
    }
    return hit;
}
PAT48 Surface runoff48(Surface s,float3 P,float3 N,float fp,int kind,unsigned seed){
    bool wood=kind==3||kind==4||kind==18;
    bool roof=kind==7||kind==20;
    float wall=1.f-ramp(.38f,.88f,fabsf(N.y));
    if(wall<.008f&&!roof)return s;
    Encounter48 e=lookup48(P,N,seed);
    float y=e.above;
    if(!roof&&e.exposed<=.001f&&(wood||y<-.33f||P.z>0.f&&P.z<175.f))return s;
    unsigned k=e.key;
    float x=e.across;
    float fieldA=grain(x,y,.882f,fp,k+244u);
    float fieldB=grain(x,y,7.67f,fp,k+11u);
    float pore=grain(x,y,41.6f,fp,k+77u);
    float fissure=ramp(.0001f,-.0021f,s.height);
    float salt=ramp(-.157f,.395f,.48f*fieldA+.61f*fieldB+.63f*pore+.22f*fissure);
    float reach=wood?.63f:kind==16?1.21f:.945f;
    float splash=ramp(reach,.031f,y-.195f*fieldA-.128f*fieldB-.091f*pore)*
                 (.48f+.52f*salt)*ramp(-.65f,-.08f,y);
    float course=(y-.086f)/3.39f;
    float down=fract1(.288f-course)*3.39f;
    float runoff=x+.018f*fieldB+.061f*fieldA+.006f*pore;
    float bay=fract1(runoff/e.pitch)-.5f;
    float jamb=fabsf(fabsf(bay)*e.pitch-fminf(.605f,.254f*e.pitch));
    float film=grain(runoff,y*.089f,9.2f,fp,k+481u);
    float strings=ramp(-.18f,.38f,film+.21f*fieldA+.28f*pore);
    float leak=ramp(.179f+fp,.012f,jamb)*ramp(1.91f,.05f,down)*(.22f+.78f*strings);
    float crown=ramp(e.top-2.7f,e.top+.62f,y);
    float apron=ramp(.58f,.032f,fabsf(y-e.top+.153f));
    float ash=sat((.043f+.132f*strings+.145f*apron+.113f*crown)*(.74f+.53f*fieldA+.33f*fieldB+.13f*fissure));
    if(roof){
        float plume=ramp(.04f,.64f,fieldA+.34f*fieldB+.4f*film);
        s.albedo=scale(s.albedo,1.f-.24f*plume-.088f*salt);
        s.roughness=sat(s.roughness+.086f*plume+.035f*fieldB);return s;
    }
    float rain=wall*(.56f+.44f*e.exposed)*(.27f*leak+.124f*strings*salt+ash);
    float damp=wall*splash*(wood?.86f:1.f);
    float3 wash=rgb(1.f-.43f*damp-.86f*rain,1.f-.50f*damp-.96f*rain,1.f-.58f*damp-rain);
    s.albedo=clamp3(mul(s.albedo,wash));
    s.roughness=sat(s.roughness+.053f*strings+.041f*fissure-.143f*damp);
    s.ao*=1.f-.066f*damp-.034f*wall*fissure;
    return s;
}
// Exterior linseed oil paint, bare oak and wet vehicle timber. Large-scale
// damage follows the grain. New colour is mixed only where the binder fails.
PAT48 Surface boards48(Surface s,float3 P,float3 N,Plane p,float fp,int kind,unsigned key){
    bool ky=P.x>540.f&&P.x<581.f&&P.z>348.f&&P.z<389.f;
    bool paint=kind==4;
    float h=P.y-road48(P);
    bool mobile=ky||(h>-.16f&&h<2.8f&&P.z< -14.f&&P.z> -75.2f);
    float u=p.x,v=p.y;
    if(ky){u=.8f*(P.x-554.f)-.6f*(P.z-370.65f);v=P.y;}
    float wave=grain(u,v,2.65f,fp,key+81u);
    float scar=grain(u,v,18.8f,fp,key+90u);
    float splinter=grain(.23f*u,v,78.f,fp,key+213u);
    float fissure=grain(.127f*u,v+.0036f*scar,142.f,fp,key+875u);
    float wetline=grain(p.x,.128f*p.y,13.4f,fp,key+149u);
    float bond=.49f*wave+.55f*scar+.51f*splinter+.3f*fissure;
    float chip=ramp(.241f,.481f,bond+.123f*fmaxf(0.f,N.y)+.19f*ramp(.0001f,-.0019f,s.height));
    float bleach=sat(.381f+.481f*wave+.286f*scar+.31f*N.y);
    float3 oak=scale(rgb(.175f,.091f,.047f),1.f+.43f*scar+.31f*splinter);
    if(paint){
        float chalk=.23f*bleach;
        s.albedo=blend(s.albedo,grey(.039f+1.19f*luma(s.albedo)),chalk);
        s.albedo=blend(s.albedo,oak,.463f*chip);
    }else{
        float wear=(mobile?.29f:.112f)*bleach;
        s.albedo=blend(s.albedo,rgb(.292f,.204f,.123f),wear);
        s.albedo=scale(s.albedo,1.f+.132f*wave+.144f*splinter+.072f*fissure);
    }
    float runoff=ramp(.027f,.58f,wetline+.35f*wave+.25f*scar);
    s.albedo=clamp3(scale(s.albedo,1.f-.179f*runoff-.112f*chip));
    s.roughness=fminf(.964f,s.roughness+.117f*chip+.067f*bleach+.046f*scar);
    s.normal=bump(s.normal,p,.025f*scar+.052f*chip,.076f*splinter+.037f*fissure);
    if(mobile){
        float mud=sat(ramp(.71f,.032f,h-.139f*scar-.132f*splinter)*(.435f+.74f*chip+.21f*wave));
        float wet=ky?ramp(.328f,.024f,P.y-.074f*scar):0.f;
        s.albedo=scale(blend(s.albedo,rgb(.083f,.050f,.025f),.64f*mud),1.f-.39f*wet);
        s.roughness=lerp1(s.roughness,.318f,.74f*wet);s.wet=fmaxf(s.wet,wet);
    }
    return s;
}
PAT48 Surface tread48(Surface s,float3 P,float3 N,float fp,unsigned key){
    float d=-P.z,x=P.x;
    bool fourth=d>526.f&&d<552.f&&x< -91.f&&x> -406.f;
    bool river=d>=8.f&&d<105.f&&x> -150.f&&x<244.f;
    if((!fourth&&!river)||N.y<.21f||fabsf(P.y-road48(P))>.35f)return s;
    float grit=grain(x,d,14.2f,fp,key+19);
    float dust=grain(x,d,.718f,fp,key+34);
    float fan=grain(.368f*x,d,1.71f,fp,key+321);
    float side=(d-534.01f)+.317f*sinf(.127f*(x+275.2f)+.281f);
    float shoulder=fminf(fabsf(d-530.f),fabsf(d-546.9f));
    float bend=.56792f*(x+275.2f)-.82308f*(d-530.86f);
    float extent=ramp(12.7f,4.f,fabsf(.82308f*(x+275.2f)+.56792f*(d-530.86f)));
    if(river){
        // Loaded porter's handbarrow, a second pair turning up to the warehouses.
        side=(d-56.847f)-.31f*(x-14.357f);
        bend=d-62.03f+.047f*(x-33.f)+.41f*sinf(.123f*x);
        extent=ramp(23.f,7.f,fabsf(x-27.f));
        shoulder=fminf(fabsf(d-73.9f),fabsf(d-67.3f+.27f*sinf(.17f*x)));
    }
    float wander=.107f*dust+.053f*grit+.052f*fan;
    float a=(fabsf(side+wander)-(river?.46f:.783f))/.188f;
    float b=(fabsf(bend+.86f*wander)-.752f)/.208f;
    float loading=river?ramp(23.f,9.f,fabsf(x-19.f)):1.f;
    float strip=sat(loading*exp2f(-a*a)+extent*exp2f(-b*b));
    float gutter=ramp(1.27f,.03f,shoulder+.23f*dust+.18f*fan);
    float joint=ramp(.0001f,-.0029f,s.height)+.67f*(1.f-N.y);
    float water=sat((.16f+.52f*gutter+.53f*strip+.37f*joint)*(.61f+.63f*dust+.26f*grit+.47f*fan));
    float soil=sat((.26f*gutter+.69f*strip+.12f+.37f*joint)*(.87f+.72f*fan+.46f*grit));
    float tint=grain(x,d,5.92f,fp,key+999);
    float3 old=s.albedo;
    float3 clay=scale(rgb(.127f,.085f,.052f),1.f+.46f*dust+.31f*grit+.19f*tint);
    s.albedo=scale(blend(old,clay,.661f*soil),1.f-.43f*water+.158f*tint+.121f*dust);
    s.roughness=fminf(.95f,fmaxf(.242f,s.roughness+.13f*tint+.071f*dust-.282f*water-.072f*strip));
    s.wet=fmaxf(s.wet,.46f*water);
    return s;
}
}
#undef PAT48
