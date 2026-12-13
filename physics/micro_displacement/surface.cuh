#pragma once
// Include the active mat1848 materials.cuh before this adapter.
// #12 owns pigment, BRDF, canonical seams and the scan parameter header.
#include "relief.cuh"
namespace md25 {
using namespace mat1848;
struct Chart {
    int kind;
    unsigned seed;
    float fp;
    bool modeled=true;  // true for separate stones, molded brick and actual boards
    int bond=1;
    float strength=1.f;
};
struct Detail {
    float height,wear,grain;
};
// The same masks supply both height and local material state. Distances
// and relief envelopes below are authoring controls, not absolute scan gains.
MD25_FN Detail local(const Chart& p,float x,float y){
    unsigned k=p.seed+39281u;
    float fp=p.fp;
    const int m=p.kind;
    float a=grain(x,y,178.f,fp,k),b=grain(.8f*x+.6f*y,.8f*y-.6f*x,630.f,fp,k+1);
    float fine=grain(x,y,2130.f,fp,k+2);
    if(m==10||m==21||m==22){
        float pitch=m==10?.00138f:.00072f;
        float u=(x+.00029f*grain(x,y,48,fp,k+3))/pitch;
        float v=(y+.00024f*grain(x,y,41,fp,k+4))/(pitch*.87f);
        float s=sinf(3.14159265f*u),t=sinf(3.14159265f*v);
        float over=s*t;
        float twist=sinf(6.2831853f*(3.f*(u+v)+.37f*b));
        float w=resolved(fp,pitch);
        float yarn=fmaxf(s*s+.43f*over,t*t-.43f*over);
        return {pitch*w*(.076f*(yarn-.85f)+.011f*twist*resolved(fp,pitch*.3f)+.029f*fine),
                0.f,w*(yarn-.85f+.13f*twist)+a*.47f};
    }
    if(m==3||m==4||m==18||m==36){
        float v=y+.0027f*grain(x,y,6.f,fp,k+3)+.00039f*grain(x*.31f,y,59.f,fp,k+4);
        float strand=grain(x*.047f,v,1080.f,fp,k+5);
        float late=grain(x*.052f,v,283.f,fp,k+6);
        float split=ramp(.19f,.43f,late+.34f*strand+.12f*b);
        float g=.52f*strand+.46f*late+.19f*fine;
        float h=.000077f*g-.000183f*split+.000028f*b;
        if(m!=4)return {h,split,g-.51f*split};
        float loss=.59f*grain(x*.63f,v,24.f,fp,k+7)+.39f*grain(x*.41f,v,91.f,fp,k+8)
                   +.33f*a+.14f*b+.11f*fine+.18f*split;
        float peel=ramp(.213f,.279f+fp*100.f,loss);
        float lip=4.f*peel*(1.f-peel);
        return {h*(.26f+.74f*peel)-.00036f*peel+.00021f*lip+.000054f*a,
                peel,g*peel+.21f*b+.19f*lip};
    }
    if(m==5||m==12){
        float oxide=grain(x,y,19.f,fp,k+3)+.49f*grain(x,y,69.f,fp,k+4)+.4f*a+.26f*b+.15f*fine;
        float wear=ramp(.081f,.297f,oxide);
        float scale=m==5?1.f:.19f;
        float pit=ramp(.25f,.4f,b+.4f*fine);
        return {scale*(.000145f*wear+.00024f*wear*(a+b)-.000135f*pit+.000046f*fine),
                wear,(.4f+wear)*(a+.83f*b+.52f*fine)-.5f*pit};
    }
    if(m==20){
        float vein=grain(x*.26f,y,81.f,fp,k+3)+.23f*a+.13f*b;
        float layer=ramp(.04f,.11f,vein)-ramp(-.23f,-.13f,-vein);
        return {.00032f*layer+.00026f*a+.000115f*b+.000045f*fine,0.f,.3f*layer+a+.57f*b};
    }
    float pit=ramp(.16f,.39f,-b-.39f*a-.25f*fine);
    float gain=m==2?1.24f:(m==34?1.13f:.84f);
    return {gain*(.00038f*a+.00018f*b+.000066f*fine-.00022f*pit),
            pit,.53f*a+.63f*b+.5f*fine-.42f*pit};
}
MD25_FN Plane chartPlane(float x,float y){return {rgb(1,0,0),rgb(0,1,0),x,y};}
// Only use synthetic joints when the corresponding macro shader owns them.
// These calls consume the actual #12 height expression, including its seed.
MD25_FN float macroHeight(const Chart& p,float x,float y){
    if(p.modeled)return 0.f;
    Plane uv=chartPlane(x,y);
    if(p.kind==1)return masonry(uv,rgb(0,0,1),grey(.3f),p.fp,p.seed,p.bond,1,0,-1,0).height;
    if(p.kind==8)return levee(uv,rgb(0,0,1),grey(.3f),p.fp,p.seed,1,0,false,false).height;
    if(p.kind==18)return timber(uv,rgb(0,0,1),grey(.3f),p.fp,p.seed,18).height;
    return 0.f;
}
struct Field25 {
    Chart p;
    MD25_FN float operator()(float u,float v)const{
        return macroHeight(p,u,v)+p.strength*local(p,u,v).height;
    }
};
MD25_FN bool supported(int m){
    return (m>=1&&m<=5)||m==8||m==10||m==12||m==18||m==20||m==21||m==22||m==33||m==34||m==36;
}
MD25_FN Query query(Chart p,float u,float v,Dir eye,Dir light,float edge=1.e6f,float grade=1.e6f){
    int m=p.kind;
    float hi=.0013f,lo=-hi,cut=.0012f;
    if(m==10||m==21||m==22){hi=.00022f;lo=-hi;cut=m==10?.00065f:.00034f;}
    if(m==3||m==36||m==18||m==4||m==5||m==12){hi=m==12?.00014f:.00064f;lo=-hi;cut=.00087f;}
    if(!p.modeled){
        if(m==1){lo=-.009f;hi=.005f;cut=.003f;}
        if(m==8){lo=-.029f;hi=.009f;cut=.003f;}
        if(m==18){lo=-.005f;hi=.0014f;cut=.002f;}
    }
    if(!supported(m))cut=0;
    return {u,v,p.fp,eye,light,lo,hi,edge,grade,cut};
}
// Compose either the resolved height gradient alone (same macro H) or
// an independent micro gradient over the existing material normal.
MD25_FN void compose(mat1848::Surface& s,Plane uv,float3 N,Chart p,Hit r,bool masks=true){
    if(r.weight<=0.f)return;
    Detail d=local(p,r.u,r.v);
    float w=r.weight*p.strength;
    float3 grad=add(scale(uv.u,r.sx),scale(uv.v,r.sy));
    grad=add(grad,scale(N,-dp(N,grad)));
    bool replaces=!p.modeled&&(p.kind==1||p.kind==8||p.kind==18);
    float3 base=scale(s.normal,1.f/fmaxf(.1f,dp(s.normal,N)));
    if(replaces)base=blend(base,N,r.weight);
    s.normal=unit(add(base,scale(grad,-1.f)));
    if(masks){
        if(p.kind==4){
            s.albedo=blend(s.albedo,rgb(.135f,.065f,.027f),w*d.wear);
            s.roughness=lerp1(s.roughness,.81f,w*d.wear);
        }else if(p.kind==5||p.kind==12){
            float oxide=w*d.wear;
            s.albedo=blend(s.albedo,p.kind==5?rgb(.154f,.047f,.016f):rgb(.049f,.126f,.095f),oxide);
            s.metallic*=1.f-oxide;
            s.f0=blend(s.f0,grey(.042f),oxide);
            s.roughness=lerp1(s.roughness,.83f,oxide);
        }
        s.albedo=clamp3(scale(s.albedo,1.f+w*.47f*d.grain));
    }
}
}
