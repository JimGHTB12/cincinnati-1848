#pragma once
#include "scan.cuh"
namespace mat1848 {
// East parcel edges, drains, eaves, ties and opening contacts in metres.
// Offline geometry survey only. Every deposit is evaluated analytically.
#if defined(__CUDA_ARCH__) || defined(__CUDACC_RTC__)
#define M48_SITE static __device__ __constant__ const
#else
#define M48_SITE static constexpr
#endif
M48_SITE unsigned rowLots[66]={
0x635d0bedu,0x000000b1u,0x40000000u,0x4e001429u,0x010095a8u,0xb1375c97u,0x59531f0au,0x028600aau,
0x31a77098u,0x51002920u,0x00000097u,0xc0000000u,0x50533340u,0x03848297u,0x3127488eu,0x4c003d67u,
0x037f8583u,0x30f71885u,0x3c50479du,0x00000080u,0x00000000u,0x380051deu,0x0780806eu,0x30170c7au,
0x2d5c5bf8u,0x07947f70u,0x2fb7107bu,0xcc57661au,0x04000063u,0x00000000u,0xbc007097u,0x0b8d8a6eu,
0x35f7f87au,0xb25d7b42u,0x0f968e5eu,0x3557d072u,0xa2628627u,0x10000052u,0x00000000u,0xa300903eu,
0x17b09c42u,0x34f7a864u,0x93739ab2u,0x1bb8b031u,0x3487985bu,0xb000a2f1u,0x1c000073u,0x00000000u,
0xa07eab84u,0x23cac46cu,0x34c7a479u,0x9000b673u,0x2797ca4du,0x34478069u,0x9156c111u,0x2800004bu,
0x00000000u,0x8b57cb84u,0x2b8b8a45u,0x34077065u,0x8a00d6a3u,0x28000030u,0x00000000u,0x8a00e577u,
0x28000030u,0x00000000u
};
M48_SITE unsigned rowSills[198]={
0x069dc91du,0x1dbdb11eu,0x352dd11eu,0x83ac9b5fu,0x9aac835du,0xb21cab60u,0x06fe15aau,0x1dfe15a6u,
0x354e15acu,0x837c9126u,0x9a1cb922u,0xb0dc8927u,0x00000000u,0x00000000u,0x00000000u,0x070d937au,
0x1d9dcb7du,0x346d937au,0x06bd4925u,0x1ddd412cu,0x34dd4924u,0x06abc32au,0x1ddbb32fu,0x34dbbb29u,
0x837b8d2bu,0x9a8b7530u,0xb16b7d2au,0x828ba104u,0x997b8105u,0xb0cb9903u,0x05ab2af1u,0x1ccb22ebu,
0x341b2af0u,0x05db54d1u,0x1cfb5ccbu,0x344b5cd0u,0x063ba102u,0x1d6bb8feu,0x345ba101u,0x063b12ecu,
0x1d6b32ecu,0x347b12ecu,0x830b5cc5u,0x9a2b74c6u,0xb12b5cc4u,0x05ab48feu,0x1c5b4903u,0x346b5100u,
0x054b5aeau,0x1c4b42edu,0x345b5aecu,0x052b7cd3u,0x1c3b64d4u,0x344b7cd5u,0x450ba0fbu,0x5c7b90f8u,
0x737b98fcu,0x44fb92ecu,0x5c6b92e9u,0x736b92edu,0xc1cb74dfu,0xd92b84dcu,0xf01b74e0u,0x814b60fdu,
0x98fb78fdu,0xafbb60feu,0x04db82f9u,0x1c6b8afdu,0x330b82f7u,0x04cb4cdfu,0x1c6b4ce4u,0x330b4cdeu,
0x04dbb0f6u,0x1c8ba0f8u,0x32bbb8f5u,0x04dae2e3u,0x1c7acae2u,0x328aeae2u,0x815bb4a7u,0x98db8ca4u,
0xaecbaca5u,0x43dbe914u,0x616c010du,0x7a5be914u,0x43ea72e9u,0x61aa82e5u,0x7a9a72e9u,0x441bbcc6u,
0x619bdcc5u,0x7a6bbcc6u,0x447bf902u,0x614c1106u,0x79abf903u,0x448b72f3u,0x61ab7af9u,0x79fb72f4u,
0x44ec6cedu,0x625c64f2u,0x7a5c6ceeu,0x443b8115u,0x618b6117u,0x795b7916u,0x441b9b0au,0x60fb7b09u,
0x795b930bu,0x441ccd08u,0x611cbd04u,0x796cc508u,0x437c891bu,0x601ca117u,0x786c891au,0x432b6b11u,
0x5fbb8310u,0x783b6b0fu,0x433d2514u,0x5fcd3d16u,0x784d2512u,0x42ec110du,0x603c0110u,0x78dc190bu,
0x430942ccu,0x60593aceu,0x78f94acbu,0x430d4499u,0x606d2c99u,0x790d4c99u,0x42acf132u,0x609cf12eu,
0x789cf932u,0x42a91af7u,0x60691af2u,0x788922f8u,0x425d74c4u,0x601d6cbfu,0x786d7cc5u,0x44bb5165u,
0x606b8164u,0x798b4967u,0x00000000u,0x00000000u,0x00000000u,0x447b1b30u,0x602b7336u,0x796b2b32u,
0x443b997du,0x5fdb4184u,0x78cb897eu,0x00000000u,0x00000000u,0x00000000u,0x44aba35fu,0x602b7b5eu,
0x78db935eu,0x439ef95bu,0x5f7ef957u,0x787ef15bu,0x43ba3b55u,0x5fca4351u,0x789a3b54u,0x439c252cu,
0x5f5c2d29u,0x782c1d2au,0x032cd916u,0x1f1cf116u,0x383ce114u,0x032b7b14u,0x1f2b8b16u,0x385b8313u,
0x033c2d0au,0x1f0c2d0eu,0x381c350au,0x02dc8280u,0x1ecc6a80u,0x379c8a81u,0x00000000u,0x00000000u,
0x00000000u,0x031c74b4u,0x1f6c64b0u,0x382c7cb5u,0x017de254u,0x1e2dca54u,0x365dda50u,0x00000000u,
0x00000000u,0x00000000u,0x00000000u,0x00000000u,0x00000000u,0x01fdc18eu,0x1e8db987u,0x368dd18cu,
0x020da429u,0x1e9db422u,0x36bdb429u,0x023d9f06u,0x1f0dbf05u,0x372d9f09u
};
M48_SITE unsigned rowHeads[45]={
0x620f85afu,0x819041afu,0x41b0622du,0x6d87850cu,0x81734cecu,0x4d7395efu,0x920b858fu,0x81ef4d8fu,
0x49f08e0cu,0x8db07defu,0x822d49f0u,0x4e2d8990u,0x75d1926cu,0x81ec566cu,0x520c65b1u,0x85ef81aeu,
0x85d04dceu,0x4def828du,0x860e8194u,0x81b04993u,0x49d0920cu,0x922e824fu,0x85d14a6fu,0x49d18973u,
0x854e81cau,0x82ca4dcbu,0x52ab866du,0x7d958d93u,0x856d4d74u,0x514d81cbu,0x8f0a864eu,0x81d1522eu,
0x4dd169ccu,0x00000000u,0x822e0000u,0x4e2e716eu,0x71b285ebu,0x0000560bu,0x00000000u,0x65cf81ceu,
0x85784dedu,0x55987df6u,0x75eb8d6fu,0x7def516fu,0x4def7a8bu
};
#undef M48_SITE
// BEGIN shared
// Individual shear folds carry the non-Gaussian cavities of molded clay.
// Their number, in-plane sizes and axes come from calibration/clay.json.
// y is up. Each hash cell scatters a different center and a bowed lip.
// The compact support fits its 3x3 neighborhood even at the AA cutoff.
M48 Field clayShear(float x,float y,float fp,unsigned k){
    Field outp;
    outp.value=0.f;outp.dx=0.f;outp.dy=0.f;
    if(fp>=.021f)return outp;
    float rate=20.613f; // sqrt(424.94 features/m²)
    float q=x*rate,r=y*rate;
    int cx=int(floorf(q)),cy=int(floorf(r));
    // The cell positions are stratified, not addresses of image texels.
    for(int j=cy-1;j<=cy+1;++j)for(int i=cx-1;i<=cx+1;++i){
        float X=(q-float(i)-.08f-.84f*dice(i,j,k+48u))/rate;
        float Y=(r-float(j)-.08f-.84f*dice(i,j,k+39u))/rate;
        if(fabsf(X)>=.050f||fabsf(Y)>=.051f)continue;
        float a=dice(i,j,k+182u);
        // Piecewise inverse CDF of projected length. Long folds taper
        // off at 69 mm, where gradual curvature segments begin to overlap.
        float len=a<.5f?.0097f+.00892f*sq(a*2.f):
                  a<.9f?.01862f+.02684f*(a-.5f)*(.91f+3.975f*(a-.5f)):
                  .04546f+.02354f*(10.f*a-9.f);
        float halfL=.715f*len;
        if(fabsf(X)>=halfL)continue;
        float b=dice(i,j,k+697u);
        float width=.00195f+.00202f*b+.0028f*sq(sq(b));
        float skew=.745f*(dice(i,j,k+711u)+dice(i,j,k+118u)-1.f)-.024f;
        float bow=.28f*(dice(i,j,k+424u)-.5f);
        float u=X/halfL;
        float v=Y-X*(skew+bow*u);
        // Quadratic edges in the exposed area leave no hard normal steps.
        // Add pixel variance to the minor axis and conserve line mass.
        float sigma=1.16f*width;
        float var=sigma*sigma+.6666667f*fp*fp*(1.f+skew*skew);
        float d=1.f-u*u-v*v/var;
        if(d<=0.f)continue;
        float strength=resolved(fp,len)*(1.f-ramp(.010f,.021f,fp))*(sigma/sqrtf(var));
        float amp=strength*(.83f+.34f*dice(i,j,k+104u));
        float partial=-4.f*amp*d;
        outp.value+=amp*d*d;
        outp.dx+=partial*(u/halfL-(skew+2.f*bow*u)*v/var);
        outp.dy+=partial*v/var;
    }
    return outp;
}
// Matched geometry supplies the bevel, course depth and hand-laid joint.
// Separate the smooth center population from sparse shear folds. Blind
// validation at 37 cm exposed excess dark shading when both were pooled.
M48 Surface firedFace(Plane p,float3 N,float3 base,float fp,unsigned k,int built){
    bool lime=built==2;
    int mat=lime?5:0;
    Wear w=scanWear(mat,p.x,p.y,fp,k);
    Surface s=plain(N,base);
    float bleach=grain(p.x,p.y,1.29f,fp,k+713u);
    float grit=grain(p.x,p.y,4.61f,fp,k+971u);
    float salt=ramp(.25f,.47f,bleach+.43f*grit);
    if(lime){
        s=substrate(s,p,w,.79f);
        s.albedo=clamp3(scale(s.albedo,1.f+.14f*grit+.13f*bleach));
        s.ao=.94f;
        s.f0=grey(.0452f);
        return s;
    }
    // Warp each fold through the underlying topography. The 180 / m
    // field is within the modeled scan band. A single deformation
    // gradient applies to both axes, including the rounded ends.
    float wScale=1.f/(1.f+fabsf(w.h)/.003f);
    float ripple=resolved(fp,.00554f);
    float offset=wScale*w.h,du=wScale*wScale*w.dx,dv=wScale*wScale*w.dy;
    if(ripple>0.f){
        Field slip=scanJet(180.f*p.x,180.f*p.y,k+417u);
        offset+=.000318f*ripple*slip.value;
        du+=.05724f*ripple*slip.dx;dv+=.05724f*ripple*slip.dy;
    }
    Field fold=clayShear(p.x+.28f*offset,p.y+.95f*offset,fp,k+319u);
    float chain=.28f*fold.dx+.95f*fold.dy;
    fold.dx+=du*chain;fold.dy+=dv*chain;
    // Saturate overlapping cuts smoothly and carry the same derivative
    // into the gradient. Absolute relief is inferred from scan slopes.
    float inv=1.f/(1.f+.47f*fold.value);
    float cut=fold.value*inv;
    float zScale=1.f/(1.f+fabsf(w.h)/.00234f);
    float dose=.56f*zScale*zScale;
    float lip=.00102f*inv*inv;
    s.height=.56f*zScale*w.h-.00102f*cut;
    s.normal=bump(N,p,dose*w.dx-lip*fold.dx,dose*w.dy-lip*fold.dy);
    float3 body=mul(base,blend(grey(1.f),w.color,.395f));
    body=scale(body,(1.f+.119f*grit+.139f*bleach)*(1.f-.36f*cut));
    s.albedo=clamp3(blend(body,rgb(.46f,.41f,.33f),.052f*salt));
    s.ao=1.f-.052f*cut;
    s.roughness=lerp1(.806f,roughCore(w.rough,w.unresolved*dose*dose),.44f+.25f*sat(cut));
    s.f0=grey(.0439f);
    return s;
}
// bond 0: five stretchers to one header course; 1: alternating Flemish.
// sillX is signed lateral distance to nearest drip point, below is positive
// under that sill. Pass below < 0 to disable. Grade and all offsets in metres.
M48 Surface masonry(Plane p,float3 N,float3 base,float fp,unsigned k,int bond,
                    float grade,float sillX,float below,float smoke){
    Surface s=plain(N,base);
    float x=p.x,y=p.y;
    float cloud=grain(x,y,.44f,fp,k+23u);
    float fire=grain(x,y,2.3f,fp,k+57u);
    float streak=noise2(x*5.f,y*.37f,k+79u);
    float wash=ramp(.6f,.94f,streak)*.27f;
    if(below>=0.f){
        float w=.043f+.06f*below+fp;
        wash+=.68f*expf(-sq((sillX+.036f*fire)/w)-below*1.5f);
    }
    float damp=ramp(.84f,.04f,grade+.38f*cloud+.25f*fire+.14f*streak);
    float soot=sat(smoke*(.51f+.53f*cloud+.37f*streak+.22f*fire)*(1.f-wash));
    float detail=resolved(fp,.11f);
    // The reference lime is a dry unoccluded sample. Darken its
    // semiporous face for retained coal dust and irregular joint depth.
    float3 lime=scale(rgb(.498679f,.468969f,.425515f),.71f+.22f*fire+.13f*cloud);
    float3 tint=blend(base,lime,bond==1?.193f:.181f);
    float seam=.18f,relief=0.f,dx=0.f,dy=0.f;
    if(detail>0.f){
        float grit=grain(x,y,74.f,fp,k+17u);
        float pores=grain(x,y,330.f,fp,k+5u);
        float drift=grain(x,y*.23f,.372f,fp,k+319u);
        float erosion=grain(x,y,16.5f,fp,k+37u);
        float cx=x+.011f*fire+.0027f*grit+.016f*drift;
        float cy=y+.023f*cloud+.006f*fire+.0023f*grit+.042f*drift+.0033f*erosion;
        float row=cy/.071f;
        int j=int(floorf(row));
        bool even=(j&1)==0;
        bool headers=(j%6)==0;
        float width=headers?.112f:.224f;
        float u=cx+.009f*(dice(j,1,k)-.5f)+(even?0.f:.112f);
        if(bond==1){
            u=cx+.009f*(dice(j,1,k)-.5f)+(even?0.f:.168f);
            float a=fract1(u/.336f)*.336f;
            headers=a>=.224f;
            width=headers?.112f:.224f;
            u=(a-(headers?.224f:0.f))+floorf(u/.336f)*width;
        }else if(headers){u+=.056f;}
        int i=int(floorf(u/width));
        float kiln=dice(i,j,k+(headers?111u:211u))-.5f;
        float edge=dice(i,j,k+301u)-.5f;
        float a=(fract1(u/width)-.5f)*width;
        float b=(fract1(row)-.5f)*.071f;
        float ex=width*.5f-fabsf(a),ey=.0355f-fabsf(b);
        float radius=.005f+.002f*edge;
        float ox=fmaxf(radius-ex,0.f),oy=fmaxf(radius-ey,0.f);
        float d=fminf(ex,ey)-fmaxf(0.f,sqrtf(ox*ox+oy*oy)-fmaxf(ox,oy));
        d-=.0043f+.0029f*edge+.0029f*grit+.0016f*pores+.0035f*erosion;
        float blur=.0016f+.43f*fp;
        float brick=ramp(-blur,blur,d);
        float body=ramp(-.002f-blur,.004f+blur,d);
        float slope=(.006f+.002f*kiln)*6.f*body*(1.f-body)/(.006f+2.f*blur);
        float ax=ramp(.002f,-.002f,ex-ey);
        Field face=field(x*25.f,y*31.f,k+64u);
        float grainW=resolved(fp,.032f);
        dx=detail*((a>0.f?-1.f:1.f)*ax*slope+.062f*grainW*face.dx+pores*.24f);
        dy=detail*((b>0.f?-1.f:1.f)*(1.f-ax)*slope+.077f*grainW*face.dy+grit*.15f);
        relief=detail*((.006f+.002f*kiln)*body-.005f+.0025f*(face.value-.5f)*grainW+.0007f*grit);
        float3 clay=mul(base,rgb(1.f+.82f*kiln,1.f+.61f*kiln+.35f*edge,1.f+.48f*kiln+.46f*edge));
        float overfire=ramp(-.29f,-.49f,kiln+.28f*erosion);
        clay=blend(clay,rgb(.068f,.041f,.034f),.42f*overfire);
        clay=scale(clay,(headers?.93f:1.f)*(1.f+.16f*erosion));
        // A kiln batch can include re-used bricks with abraded faces.
        // The full blend vanishes in the joint, avoiding a second grid.
        int batchFace=dice(i,j,k+819u)<.22f?6:0;
        Wear w=scanWear(brick>.5f?batchFace:5,x,y,fp,k);
        float coverage=fabsf(2.f*brick-1.f);
        float3 rock=mul(blend(lime,clay,brick),blend(grey(1.f),w.color,coverage));
        tint=blend(tint,rock,detail);
        dx+=coverage*detail*w.dx;dy+=coverage*detail*w.dy;
        relief+=coverage*detail*w.h;
        seam=lerp1(seam,1.f-body,detail);
    }
    float grime=soot*(.65f+.35f*seam);
    tint=blend(tint,lime,.15f*wash);
    s.albedo=clamp3(scale(tint,(1.f-.45f*damp)*(1.f-.63f*grime)*(1.f+.2f*cloud+.23f*fire)));
    s.ao=sat(1.f-.32f*seam-.14f*grime);s.height=relief;
    s.roughness=sat(.78f+.12f*seam-.27f*damp+.055f*fire);
    s.wet=.33f*damp;s.normal=bump(N,p,dx,dy);
    return s;
}
// The sources are buildings and their hardware. All lengths are metres.
// Coal is airborne or carried by runoff. Iron and soluble salts migrate
// a shorter distance. Pore filling changes the return through the layer.
struct Runoff {
    float coat,iron,salt,wet,sediment;
};
M48 Runoff dryWall(){
    Runoff r;r.coat=0.f;r.iron=0.f;r.salt=0.f;r.wet=0.f;r.sediment=0.f;return r;
}
struct WallField {
    float bend,vein,wick,bed,openAir,spatter;
};
M48 WallField wallCourse(float x,float y,float fp){
    WallField r;
    unsigned id=18480924u;
    r.openAir=grain(x,y,.364f,fp,id+118u);
    r.bend=grain(x,y*.216f,2.08f,fp,id+73u);
    r.bed=grain(x,y*1.42f,4.56f,fp,id+154u);
    r.wick=grain(x,y,13.53f,fp,id+103u);
    r.vein=grain(x+.048f*r.bend+.014f*r.bed,y*.118f,12.76f,fp,id+911u);
    r.spatter=grain(x,y,39.17f,fp,id+641u);
    return r;
}
// A pixel integrates an approximately Gaussian section, broadened by
// one sixth of its squared width in this exp(-x*x) parameterization.
M48 float wetTrace(float x,float radius,float fp){
    float variance=sq(radius)+.16666667f*sq(fp);
    float r=x*x/variance;
    if(r>=8.f)return 0.f;
    return (expf(-r)-.0003354626f)*radius/sqrtf(variance);
}
// The outflow diffuses laterally during travel. Solute precipitates at
// the dry margins where film thickness falls below the retention depth.
M48 Runoff dripFan(Runoff r,WallField b,float dx,float fall,float fp,
                   float flux,float spread,float travel,float skew,float ferrous){
    float h=fmaxf(0.f,fall);
    float variance=sq(spread)+h*(.0062f+.018f*spread);
    float radius=sqrtf(variance);
    float u=dx+(.042f*b.bend+.018f*b.bed+.007f*b.wick+.003f*b.spatter+skew*h)*ramp(0.f,.25f,h);
    float a=flux*ramp(-.035f-.5f*fp,.026f+.5f*fp,fall)
             *expf(-h/travel)*ramp(3.72f,2.66f,h);
    float broad=wetTrace(u,radius*1.59f,fp);
    float path=wetTrace(u+.022f*b.vein,radius*.46f,fp);
    float side=wetTrace(u-.061f-.035f*b.bend,.22f*radius,fp);
    float breakup=fmaxf(.19f,1.f+1.01f*b.vein+.68f*b.bed+.82f*b.wick);
    // Reach beyond the immediate shadow in a fractured sill. A warm
    // mineral rind outlines the pale path on the long-running side.
    float apron=ramp(.08f,.43f,h)*ramp(2.75f,.61f,h);
    float dirt=a*((.44f+.16f*apron)*broad+(.86f+.34f*apron)*path+.35f*side)*breakup;
    r.coat+=dirt;
    r.iron+=ferrous*a*(.83f*path+.54f*side)*breakup;
    r.salt+=a*(1.f-ferrous)*ramp(.15f,.41f,b.vein-.47f*b.wick+.51f*b.bed)
            *(.37f*fmaxf(0.f,broad-path)+.23f*side)*(.63f+.64f*apron);
    r.wet+=.096f*dirt;
    return r;
}
// Left and right ends have separate drainage. Tilting the cap redistributes
// its collected water. The lower end can also leak at an interior fracture.
M48 Runoff capWater(Runoff r,WallField b,float dx,float width,float fall,float fp,
                     int pane,int role,float supply){
    if(fall<-.21f||fall>=3.72f||fabsf(dx)>width+.88f)return r;
    float f=ramp(width+.88f,width+.54f,fabsf(dx))*supply;
    unsigned id=18480924u;
    float tilt=dice(pane,role,id+173u);
    float split=dice(pane,role,id+317u);
    float chip=dice(pane,role,id+541u);
    float drain=.32f+1.37f*sq(split)+.306f*chip;
    float slope=.021f+.083f*(dice(pane,role,id+301u)-.5f);
    float under=ramp(width+.035f+fp,width-.049f-fp,fabsf(dx)+.038f*b.bed)
               *ramp(-.044f-.35f*fp,.024f+.35f*fp,fall)
               *expf(-fmaxf(0.f,fall)*(5.4f+6.1f*chip))*ramp(1.6f,1.23f,fall);
    // Soot survives in the re-entrant corner. Lengthwise dirt is broken
    // by porous inclusions and the washed channel across the lip.
    r.coat+=f*under*(.38f+.99f*split)*fmaxf(.08f,1.f+1.13f*b.bend+1.47f*b.vein+.9f*b.wick);
    float front=ramp(-.21f,-.13f,fall)*ramp(.055f,-.025f,fall);
    // Salt-weathered stone retains soot near the lower undercut.
    // A few steeply cut channels clear its face instead of striping it.
    float pass=ramp(.17f,.47f,b.vein+.42f*b.wick+.25f*b.bed);
    float worn=ramp(-.17f,.34f,b.bend+.76f*b.bed+.38f*b.spatter);
    float ledge=ramp(-.11f,-.022f,fall);
    r.coat+=front*f*(.103f+.44f*worn+.15f*ledge)*(1.f-.6f*pass);
    r.salt+=front*f*.064f*pass;
    for(int i=0;i<2;i++){
        float signX=i==0?-1.f:1.f;
        float share=i==0?tilt:1.f-tilt;
        float j=dice(pane,role+i+5,id+53u);
        float d=dx-signX*(width-.035f-.083f*j);
        float w=.058f+.102f*j;
        if(fabsf(d)<1.13f){
            float fl=f*drain*(.27f+1.96f*sq(share))*ramp(1.13f,.87f,fabsf(d));
            r=dripFan(r,b,d,fall,fp,fl,w,.54f+.92f*share,slope+.044f*(chip-j),.04f);
        }
    }
    if(chip>.57f){
        float d=dx+width*(1.5f*dice(pane,role,id+529u)-.75f);
        r=dripFan(r,b,d,fall,fp,f*(chip-.57f)*2.8f,.041f,.78f,slope*.47f,.093f);
    }
    return r;
}
M48 float lotRight(int parcel){
    return parcel<0?15.004f:15.f+.002f*float(rowLots[3*parcel]&65535u);
}
M48 int rowParcel(float x){
    int first=0,last=21;
    for(int i=0;i<5;i++){
        int j=(first+last)>>1;
        if(x>lotRight(j)&&j<21)first=j+1;
        else last=j;
    }
    return first;
}
M48 Runoff rowContact(Runoff r,WallField b,float x,float y,float fp,int lot){
    float l=lotRight(lot-1),e=lotRight(lot);
    float outside=fmaxf(x-e,l-x);
    if(outside>.85f)return r;
    unsigned id=18480924u;
    unsigned a=rowLots[3*lot],c=rowLots[3*lot+1];
    unsigned hardware=rowLots[3*lot+2];
    unsigned condition=hardware>>30u;
    float shelter=ramp(.138f,-.138f,outside);
    float limit=ramp(.85f,.57f,outside);
    float roof=25.45f+.006f*float(a>>24u),valance=17.25f+.004f*float(c&255u);
    float pipe=e-.002f*float((a>>16u)&255u);
    float decay=.46f+.89f*dice(lot,4,id+109u);
    float soot=.22f+.97f*sq(dice(lot,45,id+29u));
    float height=roof-y;
    float gate=ramp(-.3f,.027f,height);
    float fromRoad=y-11.455f;
    float u=x-pipe+.065f*b.bend+.026f*b.bed;
    // Discharge at the foot splashes laterally. Oxide carried on the
    // masonry hangs below the metal path and pools over sheltered joints.
    float foot=ramp(1.49f,.08f,fromRoad);
    float joint=ramp(.8f,.02f,fabsf(y-valance+.21f))+.72f*ramp(1.19f,.08f,fabsf(height-.39f));
    float leak=((a>>16u)&255u)!=0u?.42f+1.09f*sq(dice(lot,44,id+392u)):0.f;
    float central=wetTrace(u,.13f+.14f*foot,fp);
    float feather=wetTrace(u-.077f*b.bend,.305f+.18f*joint+.22f*foot,fp);
    float drain=limit*gate*leak*(central+.52f*feather)*fmaxf(.07f,.8f+.7f*b.bend+.92f*b.vein
                +.67f*b.wick+1.32f*foot+.72f*joint);
    r.coat+=.78f*drain;
    r.wet+=drain*(.17f+.28f*foot);
    r.iron+=drain*(.19f+.45f*joint)*ramp(-.4f,.07f,b.bed-.42f*b.spatter);
    // Unevenly soldered joint at the pipe collar. The second path
    // turns along an absorbent bed, with a local pool at the outlet.
    if(condition==1u&&leak>0.f){
        float reach=ramp(.91f,.23f,fabsf(x-pipe))*limit;
        float rise=ramp(-.085f,.13f,height);
        float edge=.086f+.107f*ramp(3.9f,.32f,fabsf(y-valance));
        float run=u-edge-.067f*b.bed-.042f*b.wick;
        float plume=wetTrace(run,.187f+.118f*joint+.16f*foot,fp);
        float slow=wetTrace(run-.174f-.063f*b.bend,.132f+.125f*foot,fp);
        float blockage=ramp(-.21f,.31f,b.bend+.54f*b.bed+.64f*b.wick+.39f*b.openAir);
        float damp=reach*rise*(.48f+1.12f*blockage)*(.63f*plume+.4f*slow)
                 *(.82f+.53f*foot+.36f*joint);
        r.coat+=damp;
        r.wet+=damp*(.26f+.41f*foot);
        r.iron+=.27f*damp*(.24f+.72f*joint);
    }
    // Runnel sources above openings. A failed gutter sheds a wider cone,
    // with sheltered black deposits surviving a short distance below it.
    float broken=dice(lot,54,id+228u);
    float lip=x-lerp1(l+.43f,e-.37f,dice(lot,65,id+889u));
    r=dripFan(r,b,lip,height,fp,limit*(.18f+2.58f*sq(broken)),.193f,1.77f,.049f,.07f);
    float ash=gate*soot*expf(-fmaxf(0.f,height)*(1.1f+decay))+
              .28f*soot*ramp(valance+.35f,valance-.13f,y)*ramp(valance-1.19f,valance-.04f,y);
    r.coat+=shelter*(ash+.047f*soot)*fmaxf(0.f,1.f+1.47f*b.bend+1.21f*b.vein+.83f*b.wick+.58f*b.openAir);
    if(y<14.f||y>26.85f)return r;
    if((c&50331648u)!=0u){
        unsigned ties=hardware;
        float dist0=x-l-.0025f*float((c>>8u)&255u);
        float dist1=x-e+.0025f*float((c>>16u)&255u);
        if((c&16777216u)==0u)dist0=100.f;
        if((c&33554432u)==0u)dist1=100.f;
        float tie=fabsf(dist0)<fabsf(dist1)?dist0:dist1;
        if(fabsf(tie)<.62f){
            for(int k=0;k<3;k++){
                float dy=17.f+.008f*float((ties>>unsigned(10*k))&1023u)-y;
                if(dy<-.16f||dy>=3.72f)continue;
                float oxidized=dice(lot,k+(fabsf(dist0)<fabsf(dist1)?0:9),id+48u);
                float mark=limit*(.51f+.83f*oxidized)*ramp(.62f,.41f,fabsf(tie));
                r=dripFan(r,b,tie,dy,fp,mark,.059f,.46f+.5f*oxidized,.018f,.85f);
                r.coat+=mark*wetTrace(tie,.142f,fp)*wetTrace(dy,.135f,fp)*ramp(-.16f,-.09f,dy);
            }
        }
    }
    for(int j=9*lot;j<9*lot+9;j++){
        unsigned rec=rowSills[j];
        if(rec==0u)continue;
        float dx=x-l-.0035f*float(rec&2047u);
        if(fabsf(dx)>2.05f)continue;
        float dy=17.65f+.007f*float((rec>>20u)&1023u)-y;
        float halfWidth=.1f+.00125f*float((rec>>11u)&511u);
        float flow=limit*decay*((rec&2147483648u)!=0u?.73f:1.f);
        r=capWater(r,b,dx,halfWidth,dy,fp,j,0,flow);
        // On the unpiped paired frontage, runoff from one damaged end
        // follows the narrow brick pier down past the lower sash. A
        // diffuse deposit forms where the flow meets the awning rail.
        if(condition==2u&&j-9*lot==7){
            float h=fmaxf(0.f,dy);
            float edge=dx-halfWidth+.036f;
            float drift=.137f*ramp(.03f,1.28f,h)+.048f*b.bend+.038f*b.bed+.017f*b.wick;
            float wetEdge=wetTrace(edge-drift,.112f+.048f*h,fp);
            float runoff=wetTrace(edge-drift-.045f*b.vein,.044f+.012f*h,fp);
            float core=ramp(-.015f,.048f,dy)*ramp(3.48f,2.84f,h)*limit*ramp(1.24f,.95f,fabsf(edge));
            float pores=ramp(-.32f,.364f,b.bed+.51f*b.wick+.51f*b.bend+.69f*b.vein);
            float veil=core*(.58f+.85f*pores);
            float pool=wetTrace(edge-drift,.315f,fp)
                      *wetTrace(y-valance-.296f-.17f*b.bed-.24f*b.bend,.263f,fp);
            float stain=veil*((.84f*wetEdge+.77f*runoff)*expf(-h*.47f)+.71f*pool);
            r.coat+=.98f*stain;
            r.wet+=.24f*stain;
            r.salt+=.069f*veil*wetTrace(edge-drift-.169f,.087f,fp);
        }
        if((rec&1073741824u)!=0u){
            int indexHead=9*int(c>>26u)+j-9*lot;
            unsigned head=rowHeads[indexHead/2]>>unsigned(16*(indexHead&1));
            float left=.007f*float(head&31u),right=.007f*float((head>>5u)&31u);
            float stepY=((rec&2147483648u)!=0u?1.985f:1.47f)+.008f*float((head>>10u)&63u);
            r=capWater(r,b,dx+.5f*(left-right),halfWidth+.5f*(left+right),dy+stepY,fp,j,17,flow*.69f);
        }
    }
    return r;
}
// Porosity draws water above the short splash zone. The evaporating
// boundary of that wick is a broken mineral bloom. Coarse grains fall
// out close to the ground, while finer ash reaches further up the wall.
M48 Runoff splashLine(Runoff r,WallField b,float grade,float trap,float exposure){
    if(grade>=2.4f)return r;
    float horizon=.81f+.72f*b.openAir+.54f*b.bend+.27f*b.bed+.152f*b.wick
                +.086f*b.spatter+.11f*trap+.15f*sat(r.wet);
    float line=grade-fminf(1.68f,fmaxf(.41f,horizon));
    float wick=ramp(.261f,-.315f,line);
    float rag=ramp(.029f,.39f,.48f*b.vein+.56f*b.wick+b.spatter+.13f*trap);
    float grit=ramp(.24f,.46f,.62f*b.bed+.67f*b.wick+b.spatter+.08f*trap);
    float dust=ramp(1.73f,.025f,grade-.46f*b.bend-.18f*b.wick-.35f*b.openAir);
    float toe=ramp(.49f,.028f,grade-.22f*b.bed-.14f*b.spatter);
    float deposit=(.19f+.54f*rag+.61f*grit)*dust+.54f*toe;
    float bloom=ramp(.247f,.037f,fabsf(line-.01f))*
            ramp(-.006f,.37f,b.bed-b.spatter+.42f*b.vein+.29f*b.wick);
    r.wet+=exposure*(.69f*wick+.31f*toe+.15f*dust);
    r.sediment+=exposure*(.67f*deposit+.29f*grit*dust);
    r.coat+=exposure*(.53f*wick+.82f*toe+.18f*rag*dust+.22f*trap*dust
              +.44f*dust*fmaxf(.05f,1.f+b.bend+1.23f*b.vein+1.15f*b.bed));
    r.salt+=exposure*.43f*bloom;
    return r;
}
M48 float filledPores(float dry,float trapped){
    return dry*(1.f-trapped)/(1.f-dry*trapped);
}
// Optical depth mixes each scattering deposit with the return below.
// The damp substrate has a bounded internal-reflection series. On dry
// porous rock a weak ash layer broadens the original roughness lobe.
M48 Surface weatherWall(Surface s,Runoff r,float porosity,float exposure){
    float wet=sat(r.wet*exposure);
    float trap=wet*porosity;
    float3 a=s.albedo;
    a=rgb(filledPores(a.x,trap),filledPores(a.y,trap),filledPores(a.z,trap));
    float iron=1.f-expf(-exposure*r.iron);
    // Multiple upstream sources share finite pore area. At high input
    // concentration additional suspended particles wash past the crust.
    float tau=r.coat/(1.f+.29f*r.coat);
    float coal=1.f-expf(-exposure*tau);
    float mud=1.f-expf(-exposure*r.sediment);
    float salt=1.f-expf(-exposure*r.salt*(1.f-.8f*wet));
    a=blend(a,rgb(.118f,.038f,.012f),iron);
    a=blend(a,rgb(.0153f,.0131f,.0119f),coal);
    a=blend(a,blend(rgb(.161f,.108f,.061f),rgb(.053f,.034f,.020f),wet),mud);
    a=blend(a,rgb(.426f,.373f,.295f),salt);
    s.albedo=clamp3(a);
    float dust=1.f-(1.f-coal)*(1.f-mud)*(1.f-salt);
    s.roughness=lerp1(lerp1(s.roughness,.888f,.61f*dust),.359f,.73f*wet);
    s.f0=blend(s.f0,grey(.022f),.74f*wet);
    s.wet=1.f-(1.f-s.wet)*(1.f-wet);
    return s;
}
M48 Surface rowSoil(Surface s,float x,float y,float fp,float porosity,float exposure,bool wood){
    float end=ramp(14.79f,15.15f,x)*ramp(132.73f,132.32f,x);
    if(exposure<=0.f||end<=0.f)return s;
    WallField b=wallCourse(x,y,fp);
    Runoff r=dryWall();
    int idx=rowParcel(x);
    int first=idx>0&&x-lotRight(idx-1)<.85f?idx-1:idx;
    int last=idx<21&&lotRight(idx)-x<.85f?idx+1:idx;
    for(int i=first;i<=last;++i)r=rowContact(r,b,x,y,fp,i);
    float trap=ramp(.00003f,-.00193f,s.height);
    // The vertical foundation below the projecting foot is outside
    // this catchment. Exposed stone at the lip can retain patchy water.
    float grade=(y-11.455f)*(wood?1.37f:1.f);
    exposure*=ramp(-.425f,-.08f,grade);
    r=splashLine(r,b,grade,trap,wood?.76f:1.f);
    // A projecting canvas intercepts splash at the nearest two piers.
    // Clean sun-warmed stone retains its original kiln or quarry color.
    float covered=ramp(1.98f,.16f,grade);
    if(covered>0.f){
        float dry=0.f;
        for(int j=first;j<=last;j++){
            if((rowLots[j*3+2]>>30u)==3u){
                float dx=fmaxf(lotRight(j-1)-x,x-lotRight(j));
                dry=ramp(.621f,.049f,dx+.153f*b.bend+.073f*b.wick)*ramp(.85f,.67f,dx);
            }
        }
        exposure*=1.f-.691f*dry*covered;
    }
    if(wood)r.salt*=.051f;
    return weatherWall(s,r,porosity,exposure*end);
}
M48 Surface rowClay(Plane p,float3 N,float3 base,float fp,unsigned k,float smoke,int built){
    Surface s=plain(N,base);
    float front=ramp(14.79f,15.15f,p.x)*ramp(132.73f,132.32f,p.x);
    if(built==0)s=masonry(p,N,base,fp,k,1,p.y-11.455f+2.f*front,0.f,-1.f,(1.f-front)*smoke);
    else s=firedFace(p,N,base,fp,k,built);
    return s;
}
M48 Surface cassillyBrick(Plane p,float3 N,float3 base,float fp,unsigned k,float smoke,int built){
    Surface s=rowClay(p,N,base,fp,k,smoke,built);
    return rowSoil(s,p.x,p.y,fp,built==2?.56f:.45f,built==2?1.13f:1.f,false);
}
// END shared
}
