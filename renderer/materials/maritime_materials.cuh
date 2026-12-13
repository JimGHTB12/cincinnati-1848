#pragma once
#include "scan.cuh"
namespace mat1848 {
// Pass p.x aligned with grain, p.y across boards. Kind 4 retains the
// supplied pigment (including lettering), kind 18 has caulked deck seams.
M48 Surface timber(Plane p,float3 N,float3 base,float fp,unsigned k,int kind,bool fresh=false,bool matched=false){
    Surface s=plain(N,base);
    float x=p.x,y=p.y;
    float wash=grain(x,y,1.3f,fp,k+6u),chip=grain(x,y,23.f,fp,k+7u);
    float dust=grain(x,y,117.f,fp,k+5u);
    float t=(y+.002f*wash)/.182f;
    int j=int(floorf(t)),i=int(floorf(x/1.72f));
    // matched means the asset already supplies real log edges and saw cuts.
    // Suppress the synthetic pitch everywhere, including its knot and wear masks.
    float board=matched?0.f:dice(0,j,k+3u)-.5f;
    float u=fract1(x/1.72f)-.16f-.68f*dice(i,j,k+15u);
    float v=fract1(t)-.18f-.64f*dice(i,j,k+19u);
    float knot=matched?0.f:expf(-sq(u*27.f)-sq(v*6.f))*resolved(fp,.06f);
    // A longitudinal cut through eccentric annual growth shells. The
    // distance to the pith changes with saw angle, bow and local knots.
    float across=matched?.074f+.013f*wash:(fract1(t)-.5f)*.182f;
    float offset=.061f+.054f*board+.012f*wash+.0027f*chip;
    float radial=sqrtf(sq(across+.081f*board)+sq(offset+.004f*sinf(1.19f*x)));
    float phase=y+.009f*wash+.037f*knot*v+.017f*board+.016f*knot;
    float early=noise2(x*1.75f,phase*93.f,k+37u)-.5f;
    float rings=resolved(fp,.008f)*(noise2(x*5.f,phase*192.f,k+10u)-.5f);
    float phaseR=radial*(137.f+18.f*board)+.14f*wash+1.3f*knot;
    if(matched)phaseR=phase*142.f+.53f*wash;
    float late=resolved(fp,.009f)*(ramp(.36f,.92f,sinf(6.2831853f*phaseR))-.27f);
    float streak=resolved(fp,.022f)*early+.61f*rings-.54f*late;
    float split=resolved(fp,.011f)*ramp(.26f,.49f,early+.27f*rings);
    float side=fabsf(fract1(t)-.5f)*.182f;
    float seam=kind==18&&!matched?resolved(fp,.13f)*ramp(.088f-fp*.5f,.091f+fp*.5f,side):0.f;
    // Wear tracks grain, ring checks and edges rather than low-frequency clouds.
    float edgeWear=matched?0.f:resolved(fp,.042f)*ramp(.065f,.091f,side);
    float wear=.13f*wash+.48f*chip+.57f*dust+.46f*split+.21f*knot+.23f*edgeWear;
    float peel=kind==4?ramp(.366f,.504f+fp*6.f,wear):0.f;
    if(fresh)peel*=.093f;
    float blister=4.f*peel*(1.f-peel);
    float3 color=kind==4?blend(base,rgb(.191f,.104f,.049f),peel):base;
    float strength=kind==4?.19f+.81f*peel:1.f;
    float value=1.f+.18f*wash+.091f*chip+.11f*dust+strength*(.31f*streak-.27f*split-.44f*knot+.21f*board)*resolved(fp,.16f);
    s.albedo=clamp3(scale(color,value*(1.f-.6f*seam)));
    s.roughness=sat((kind==4?.48f:.72f)+.22f*peel+.11f*wash+.095f*dust);
    s.height=.00042f*streak-.00038f*peel+.00051f*blister-.003f*seam-.00045f*split;
    s.ao=1.f-.32f*seam-.12f*blister-.16f*split;
    s.normal=bump(N,p,.065f*chip+.17f*blister*dust,.23f*strength*streak+.09f*dust+.22f*blister*chip+(fract1(t)>.5f?-.33f:.33f)*seam);
    return s;
}
// For cylinders supply arc length, height and radial normal via an unwrapped Plane.
M48 Surface metal(Plane p,float3 N,float3 base,float fp,unsigned k,bool brass,bool rivets,bool fresh=false){
    Surface s=plain(N,base);
    float x=p.x,y=p.y;
    float patina=grain(x,y,4.f,fp,k+1u),pits=grain(x,y,86.f,fp,k+2u);
    float heat=grain(x,y,.83f,fp,k+3u);
    float drip=noise2(x*39.f+.49f*patina,y*1.5f,k+33u);
    float ox=brass?ramp(.135f,.47f,patina+.39f*pits+.6f*heat):
        .065f*ramp(.24f,.48f,.71f*patina+.55f*pits+.28f*heat);
    float dx=0.f,dy=0.f,cap=0.f,line=0.f;
    if(rivets && fp<.055f){
        float b=(fract1(y/.843f+.5f)-.5f)*.843f;
        float a=(fract1((x+.036f*floorf(y/.843f+.5f))/.074f+.5f)-.5f)*.074f;
        float r2=sq(a)+sq(b);
        float w=.009f+.45f*fp;
        cap=ramp(w*w,0.f,r2)*resolved(fp,.04f);
        line=ramp(.004f+fp,0.f,fabsf(b))*resolved(fp,.073f);
        dx=-a/w*cap*1.7f;dy=-b/w*cap*1.7f;
        if(b<0.f)ox=sat(ox+.53f*expf(9.f*b-sq(a/.012f))*drip*resolved(fp,.074f));
    }
    float runoff=resolved(fp,.031f)*ramp(.66f,.95f,drip)*ramp(-.25f,.31f,heat+.3f*patina);
    ox=sat(ox+(brass?.6f:.095f)*runoff);
    if(!brass){
        ox=sat(ox+.18f*line*drip+.23f*cap);
        if(fresh)ox*=.26f;
    }
    if(brass&&fresh)ox*=.085f;
    float3 oxide=brass?rgb(.061f,.121f,.087f):rgb(.103f,.044f,.023f);
    float3 conductor=brass?rgb(.89f,.648f,.294f):blend(rgb(.11f,.102f,.094f),rgb(.071f,.087f,.121f),ramp(-.14f,.32f,heat));
    float exposed=brass?.95f:sat(.34f+.38f*patina+.31f*cap);
    s.metallic=(1.f-ox)*exposed;
    s.f0=blend(grey(.043f),conductor,s.metallic);
    s.albedo=clamp3(scale(blend(base,oxide,ox),1.f+.31f*patina+.24f*pits-.37f*line));
    s.roughness=sat((brass?.224f:.48f)+.31f*ox+.21f*pits+.1f*heat);
    float polished=brass&&fresh?.19f:1.f;
    s.normal=bump(N,p,dx+.09f*pits*polished,dy+(.042f*patina+.075f*pits)*polished);
    s.ao=1.f-.17f*line-.09f*ox;s.height=.005f*cap-.00074f*line+.00029f*pits;
    return s;
}
// Integrate a thin stripe across the pixel. Signed distance in metres.
M48 float stripe(float d,float width,float fp){
    float w=fmaxf(.00035f,fp);
    return sat((fminf(.5f*w,d+.5f*width)-fmaxf(-.5f*w,d-.5f*width))/w);
}
// Broadside boards, paint crazing and fastener run-off. The coordinates
// must remain in rest space if the vessel is heaving.
M48 Surface paintBoards(Surface s,Plane p,float fp,unsigned k,bool sign){
    float x=p.x,y=p.y;
    float wash=grain(x,y,1.19f,fp,k+53u);
    float dirt=grain(x,y,8.11f,fp,k+139u);
    float height=sign?.171f:.196f;
    float t=(y+.0036f*wash+.0014f*dirt)/height;
    int row=int(floorf(t));
    float d=(fract1(t+.5f)-.5f)*height;
    float w=resolved(fp,height);
    float joint=stripe(d,.0035f+.0021f*dirt,fp)*w;
    float course=dice(0,row,k+29u);
    float fade=1.f+w*(course-.5f)*.098f;
    float cut=(fract1((x+4.1f*course)/4.1f+.5f)-.5f)*4.1f;
    float butt=stripe(cut,.0032f,fp)*w;
    float side=fabsf(cut)-.03f;
    float yNail=(fract1(t)-.68f)*height;
    float nail=sq(side)+sq(yNail);
    float bleed=expf(-sq((side+.007f*dirt)/(.009f+.36f*fp))-sq(yNail/.067f));
    float rust=w*ramp(.36f,.88f,course)*sat(bleed*ramp(.012f,-.014f,yNail)+ramp(.00027f,0.f,nail));
    float cracks=0.f;
    if(fp<.022f){
        float split=(fract1((y+.0037f*dirt+.0018f*grain(x,y,69.f,fp,k+11u))/.035f)-.5f)*.035f;
        cracks=stripe(split,.00082f,fp)*resolved(fp,.035f)*ramp(.125f,.44f,wash+.73f*dirt);
    }
    float rim=sign?expf(-fmaxf(0.f,y-1.84f)*3.1f):0.f;
    float smudge=sat(.028f+.14f*rim-.052f*wash+.083f*dirt+.16f*expf(-76.f*fabsf(d))*w);
    float value=fade*(1.f-.36f*joint-.27f*butt-.38f*cracks-.27f*smudge);
    s.albedo=clamp3(blend(scale(s.albedo,value),rgb(.201f,.073f,.018f),.79f*rust));
    s.ao*=1.f-.11f*joint-.07f*butt;
    s.height-=.0012f*joint+.0004f*cracks;
    s.normal=bump(s.normal,p,.07f*butt,(d>0.f?.19f:-.19f)*joint+.023f*w*(course-.5f));
    if(sign){s.roughness=.752f+.071f*dirt+.052f*wash;s.f0=grey(.032f);}
    return s;
}
M48 Surface waterBand(Surface s,Plane p,float fp,float head,unsigned k){
    float stain=grain(p.x,p.y,3.1f,fp,k+418u);
    float weep=noise2(p.x*23.f+.4f*stain,p.y*2.f,k+521u);
    float level=head+.091f*stain+.019f*(weep-.5f);
    float high=ramp(.285f+fp,.046f,level)*(.66f+.34f*weep);
    float film=ramp(.089f+fp,-.014f,level);
    float scum=expf(-sq((level-.093f)/(.019f+fp)))*resolved(fp,.08f);
    s.albedo=blend(s.albedo,rgb(.097f,.072f,.038f),scum*.25f*weep);
    s.albedo=mul(s.albedo,rgb(1.f-.49f*high,1.f-.4f*high,1.f-.52f*high));
    s.roughness=lerp1(s.roughness,.106f,film);
    s.f0=blend(s.f0,grey(.02037f),film);s.wet=film;
    return s;
}
// This fabric was dyed. Transport only its normalized weave contrast
// to flax and wool. Pigment and broad folds belong to the actual cloth.
M48 Surface weaveRelief(Surface s,Plane p,float fp,unsigned k,float strength,bool wool=false){
    Wear w=scanWear(wool?13:12,p.x,p.y,fp,k);
    float value=luma(w.color);
    s.albedo=clamp3(scale(s.albedo,lerp1(1.f,value,strength)));
    s.normal=bump(s.normal,p,strength*w.dx,strength*w.dy);
    s.height+=strength*w.h;
    // Keep authored finish underneath the fibrils of a sack or oilcloth.
    s.roughness=sat(lerp1(s.roughness,roughCore(w.rough,w.unresolved),.39f*strength));
    return s;
}
// Bale geometry and bindings are supplied by the fleet team. The two
// noise scales describe drape and smaller gathered wrinkles respectively.
// No regular spacing or baked-in ties obscures their changes to the mesh.
M48 Surface bale(Plane p,float3 N,float3 base,float fp,unsigned k){
    Surface s=plain(N,base);
    float x=p.x,y=p.y;
    float batch=grain(x,y,1.63f,fp,k+307u);
    float crease=grain(x,y,7.3f,fp,k+61u);
    float soil=grain(x,y,18.f,fp,k+51u);
    float lint=grain(x,y,189.f,fp,k+197u);
    float arc=x+.19f*batch+.025f*crease;
    Field gather=field(arc*32.f,y*6.f,k+119u);
    float strength=resolved(fp,.039f)*(.68f+.41f*crease);
    float ridge=strength*(gather.value-.5f);
    float grime=ramp(-.07f,-.48f,batch+.67f*soil+.53f*ridge);
    float3 flax=mul(base,rgb(1.f-.22f*grime,1.f-.32f*grime,1.f-.41f*grime));
    s.albedo=clamp3(scale(flax,.91f+.24f*batch+.11f*soil+.11f*lint+.21f*ridge));
    s.height=.0064f*ridge+.0024f*crease;
    s.normal=bump(N,p,.19f*strength*gather.dx+.047f*lint,.043f*strength*gather.dy+.082f*soil);
    s.roughness=.85f+.12f*lint;s.f0=grey(.029f);s.ao=1.f-.13f*grime;
    return weaveRelief(s,p,fp,k,.87f);
}
// Optional directional highlights for a longitudinal saw cut. The tangent
// is the direction of the grain, reprojected onto the perturbed normal.
M48 float3 timberBrdf(Surface s,float3 V,float3 L,float3 grainDirection,float anisotropy){
    float3 n=s.normal;
    float nv=sat(dp(n,V)),nl=sat(dp(n,L));
    if(nv<=0.f||nl<=0.f)return grey(0.f);
    float3 t=add(grainDirection,scale(n,-dp(grainDirection,n)));
    if(dp(t,t)<1.e-8f)return brdf(s,V,L);
    t=unit(t);
    float3 b=rgb(n.y*t.z-n.z*t.y,n.z*t.x-n.x*t.z,n.x*t.y-n.y*t.x);
    float3 h=unit(add(V,L));
    float a=sq(fmaxf(.045f,s.roughness)),aspect=sqrtf(1.f-.9f*sat(anisotropy));
    float at=a*aspect,ab=a/aspect;
    float d=sq(dp(h,t)/at)+sq(dp(h,b)/ab)+sq(dp(h,n));
    float D=1.f/(3.14159265f*at*ab*d*d);
    float gv=nv+sqrtf(sq(at*dp(V,t))+sq(ab*dp(V,b))+nv*nv);
    float gl=nl+sqrtf(sq(at*dp(L,t))+sq(ab*dp(L,b))+nl*nl);
    float3 spec=scale(fresnel(s.f0,dp(V,h)),D/(gv*gl));
    float trans=(1.f-pow5(1.f-nv))*(1.f-pow5(1.f-nl));
    float3 diffuse=mul(s.albedo,add(grey(1.f),scale(s.f0,-1.f)));
    return add(spec,scale(diffuse,.318309886f*trans*(1.f-s.metallic)));
}
}
