#pragma once
// Optional geometry-dependent trapped sediment for static, dry hero assets.
// Include in director transport after day.inl. Operates in internal ENU.
// Probes measure access for dust and abrasion, not a second lighting term.
namespace md25 {
static __device__ __noinline__ void sediment(mat1848::Surface& s,V p,V face,unsigned kind,float fp){
    if(fp>=.00145f||p.z<.93f||(kind!=3&&kind!=36&&kind!=4&&kind!=5&&kind!=2&&kind!=8))return;
    if(p.x>290.f&&p.x<292.f&&p.z>19.f&&p.z<21.f)return;
    bool metal=kind==5,rock=kind==2||kind==8;
    V u=unit(cross(face,fabsf(face.z)>.9f?Y:Z)),v=cross(face,u);
    auto pl=mat1848::plane(toWorld(p),toWorld(face));
    float a=pl.x,b=pl.y;
    float broad=mat1848::grain(a,b,7.f,fp,4981);
    float patch=mat1848::grain(a,b,49.f,fp,761);
    float sand=mat1848::grain(a,b,429.f,fp,991);
    float stipple=mat1848::grain(a,b,1237.f,fp,65);
    float rotation=2.13f*broad+.71f*patch;
    float reach=(rock?.019f:.028f)*(1.f+.54f*patch+.38f*sand);
    float trapped=0.f;
    // Two tilted rings of 4 directions, radii 4–30 mm. Use actual
    // surrounding geometry so a barrel rim differs from a bare tabletop.
    #pragma unroll 1
    for(int j=0;j<8;j++){
        float angle=rotation+1.570796327f*(j&3)+(j>=4?.78539816f:0.f);
        float z=j>=4?.27f:.59f;
        V dir=face*z+(u*cosf(angle)+v*sinf(angle))*sqrtf(1.f-z*z);
        float radius=j>=4?reach:reach*.33f;
        if(blocked(p+face*.00023f,dir,radius))trapped+=j>=4?.095f:.155f;
    }
    float up=smooth(.49f+.51f*face.z);
    float catchment=smooth(trapped*1.93f);
    float attenuation=smooth((.00145f-fp)/.00085f);
    float density=clamp01(.51f+.45f*broad+.67f*patch+.63f*sand+.38f*stipple);
    float film=attenuation*clamp01((.06f*up+.89f*catchment)*density*(.6f+.4f*up));
    float3 soot=metal?mat1848::rgb(.087f,.035f,.014f):mat1848::rgb(.041f,.029f,.019f);
    float load=film*(rock?.69f:.93f);
    s.albedo=mat1848::blend(s.albedo,soot,load);
    s.roughness=mat1848::lerp1(s.roughness,.89f,load);
    if(metal){
        s.metallic*=1.f-load;
        s.f0=mat1848::blend(s.f0,mat1848::grey(.041f),load);
    }
    float crust=film*(.24f*sand+.34f*stipple);
    s.normal=mat1848::bump(s.normal,pl,crust,.52f*crust+.12f*film*patch);
}
}
