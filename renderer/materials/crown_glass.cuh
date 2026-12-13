#pragma once
#ifndef M48_HAVE_PANE
#define M48_HAVE_PANE 1
#endif
#ifndef M48_HAVE_THIN_PANE
#define M48_HAVE_THIN_PANE 1
#endif
#ifndef M48_HAVE_STREET_PANE
#define M48_HAVE_STREET_PANE 1
#endif
#ifndef M48_HAVE_RIVER_PANE
#define M48_HAVE_RIVER_PANE 1
#endif
#ifndef M48_HAVE_RESOLVED_PANE
#define M48_HAVE_RESOLVED_PANE 1
#endif
#include "common.cuh"
namespace mat1848 {
M48 float glassFresnel(float mu,float eta){
    float c=sat(mu),t=sqrtf(1.f-(1.f-c*c)/(eta*eta));
    return .5f*(sq((c-eta*t)/(c+eta*t))+sq((eta*c-t)/(eta*c+t)));
}
M48 float3 reflected(float3 V,float3 N){return add(scale(N,2.f*dp(V,N)),scale(V,-1.f));}
// Sky/river inputs are radiances sampled along reflected(V,s.normal).
// room is already lit. Keep exterior reflection independent of local shadow.
M48 float3 windowLight(Surface s,float3 V,float3 sky,float3 river,float3 room){
    float3 R=reflected(V,s.normal);
    float f=glassFresnel(fabsf(dp(s.normal,V)),1.517f);
    return blend(room,blend(river,sky,ramp(-.034f,.034f,R.y)),f);
}
// p origin at pane centre when available. crown=false models drawn cylinder.
M48 Surface glass(Plane p,float3 N,float3 V,float3 base,float fp,unsigned k,bool crown){
    Surface s=plain(N,base);
    float x=p.x,y=p.y;
    float cx=x+.28f+.11f*dice(2,1,k),cy=y-.16f;
    float r=sqrtf(cx*cx+cy*cy+.00001f);
    float d=crown?r:x;
    Field ripple=field(x*5.3f,y*4.2f,k+62u);
    float cord=resolved(fp,.034f)*sinf(176.f*d+3.f*ripple.value);
    float w=resolved(fp,.20f);
    float dx=.012f*w*ripple.dx+.005f*cord*(crown?cx/r:1.f);
    float dy=.0095f*w*ripple.dy+.005f*cord*(crown?cy/r:0.f);
    s.normal=bump(N,p,dx,dy);
    s.height=.00226f*w*(ripple.value-.5f)-.0000284f*resolved(fp,.034f)*cosf(176.f*d+3.f*ripple.value);
    float dirt=grain(x,y,44.f,fp,k+411u);
    s.roughness=.103f+.056f*dirt+.038f*(1.f-w);
    s.f0=grey(.0422f);
    // Two virtual planes behind the sash. Project through a parallel slab:
    // exit direction equals incident, with a small refracted lateral offset.
    float nz=fmaxf(.12f,fabsf(dp(V,N)));
    float vx=dp(V,p.u)/nz,vy=dp(V,p.v)/nz;
    float offset=.0028f*nz/sqrtf(1.517f*1.517f-1.f+nz*nz);
    float q=x-(.19f+offset)*vx;
    float z=y-(.19f+offset)*vy;
    float u=x-(2.7f+offset)*vx,b=y-(2.7f+offset)*vy;
    float folds=.5f+.5f*resolved(fp,.082f)*sinf(73.f*q+3.f*noise2(q*5.f,z,k));
    float cloth=ramp(.62f,.77f,noise2(q*1.19f,z*.37f,k+33u)+.08f*folds);
    float wall=noise2(u*.57f,b*.92f,k+121u);
    float opening=ramp(.52f,.87f,noise2(u*.81f,b*.47f,k+184u));
    float bounce=noise2(x*.74f,y*.32f,k+191u);
    float shadow=noise2(u*2.7f,b*.44f,k+71u);
    float3 recess=add(scale(base,.23f),scale(rgb(.058f,.043f,.028f),(.26f+wall)*(.32f+shadow)));
    recess=add(scale(recess,.55f+1.19f*bounce),scale(rgb(.132f,.116f,.082f),opening));
    s.albedo=clamp3(blend(recess,scale(rgb(.319f,.272f,.201f),.41f+.56f*folds),.79f*cloth));
    return s;
}
// Each sash has one depth, reflection rake, dust and fabric state. Use
// unwrapped screen-independent coordinates to keep the painted room still.
M48 Surface sash(Plane p,float3 N,float3 V,float3 base,float fp,unsigned k){
    int bay=int(floorf((p.x-10.f)/2.31666667f));
    int floorId=int(floorf((p.y-15.74705f)/3.47f));
    unsigned room=avalanche(unsigned(bay)*313u+unsigned(floorId)*7133u+k);
    p.x-=11.158333f+2.31666667f*float(bay);
    p.y-=17.48205f+3.47f*float(floorId);
    Surface s=glass(p,N,V,base,fp,room,true);
    float nx=dp(V,p.u)/fmaxf(.17f,fabsf(dp(V,N)));
    float ny=dp(V,p.v)/fmaxf(.17f,fabsf(dp(V,N)));
    float depth=1.21f+2.7f*dice(bay,floorId,room+45u);
    float x=p.x-depth*nx,y=p.y-depth*ny;
    float wall=noise2(x*1.15f,y*.73f,room+4u);
    float reflectedLight=dice(bay,floorId,room+58u);
    // Oblique daylight strip on the opposite wall. The reveal supplies
    // a shadow toward the upper edge of the sash.
    float light=ramp(.16f,.035f,fabsf(.39f*x+.071f*y+.81f*reflectedLight));
    float warm=reflectedLight*(.48f+.68f*wall)+.38f*light;
    float occlusion=ramp(.92f,.27f,p.y+.06f*nx);
    float3 back=scale(rgb(.096f,.079f,.055f),(.16f+warm)*(.35f+.65f*occlusion));
    float3 roomColor=blend(back,s.albedo,.18f+.57f*dice(bay,floorId,room+27u));
    // Tilt varies by individual small glazing square.
    int a=int(floorf((p.x+.642f)/.428f)),b=int(floorf((p.y+1.f)/.5f));
    float tiltX=dice(a,b,room+17u)-.5f,tiltY=dice(a,b,room+18u)-.5f;
    s.normal=bump(s.normal,p,.037f*tiltX,.029f*tiltY);
    float haze=ramp(.63f,.91f,noise2(p.x*17.f,p.y*1.9f,room+83u));
    s.roughness=sat(s.roughness+.033f*tiltY+.047f*haze);
    s.albedo=clamp3(blend(roomColor,rgb(.188f,.166f,.134f),.067f*haze));
    return s;
}
// A thin sheet has two coupled interfaces. Sum the entire incoherent internal
// series for each polarization before averaging (important at grazing).
struct SheetBand {float reflectance,transmittance;};
M48 SheetBand slabBand(float rs,float rp,float attenuation){
    float a=sat(attenuation);
    float ts=sq(1.f-rs)*a/fmaxf(1.e-8f,1.f-sq(a*rs));
    float tp=sq(1.f-rp)*a/fmaxf(1.e-8f,1.f-sq(a*rp));
    SheetBand b={.5f*(rs+rp+a*(rs*ts+rp*tp)),.5f*(ts+tp)};
    return b;
}
M48 bool cassillySheet(int kind,float3 P){
    return kind==6&&P.x>=10.50f&&P.x<=148.50f&&P.y>=15.80f&&P.y<=26.f&&
           P.z>=-76.290f&&P.z<=-76.065f;
}
// Only opt in after fitting single-skin glass and actual rooms to
// the north row. Call in the light connection and continuation paths.
// The normal may be face-forwarded by the caller on either side.
M48 bool streetSheet(int kind,float3 P,float3 N){
    return kind==6&&P.x> -310.f&&P.x< -10.f&&P.z> -554.45f&&P.z< -550.78f&&
           P.y>28.33f&&P.y<45.f&&fabsf(N.z)>.92f;
}
// Front gallery, crossing cabin and all four wheelhouse walls are
// real single skins. Gate the engine sashes separately on their mesh
// revision. Use this same predicate for continuation and light paths.
M48 bool riverSheet(int kind,float3 P,float3 N,bool engineReady=false){
    if(kind!=6||P.x<34.18f||P.x>49.80f||P.y<3.01f||P.y>13.49f||P.z<10.28f||P.z>19.35f)return false;
    bool flank=fabsf(N.z)>.92f,end=fabsf(N.x)>.92f;
    bool gallery=flank&&P.x>=40.4f&&P.x<=49.15f&&P.y>=9.125f&&P.y<=10.14f&&
                 fabsf(P.z-14.097f)<.018f;
    bool cabin=end&&fabsf(P.x-49.78f)<.018f&&P.y>=9.57f&&P.y<=10.05f&&
               P.z>=12.68f&&P.z<=13.705f;
    bool wheel=P.x>=44.78f&&P.x<=48.22f&&P.y>=12.14f&&P.y<=13.49f&&
               P.z>=10.28f&&P.z<=13.72f&&
               ((end&&fabsf(P.x-46.5f)>1.59f)||(flank&&fabsf(P.z-12.f)>1.59f));
    bool engine=engineReady&&flank&&P.x>=34.18f&&P.x<=38.89f&&P.y>=3.01f&&P.y<=3.91f&&
                fabsf(P.z-19.285f)<.063f;
    return gallery||cabin||wheel||engine;
}
// The north street has several different sash patterns, so a regular
// square lattice of tilts would introduce false seams inside the glass.
// Sum bow from setting the sheet, drawn undulation, and a weak curved
// stria following the undulation. Differentiate the same height in
// metres for both the returning ray and the direct-light connection.
M48 Surface streetOptic(Plane p,float3 N,float fp,unsigned k,float x0=-240.f,float y0=32.f){
    Surface s=plain(N,grey(0.f));
    float x=p.x-x0,y=p.y-y0;
    Field bow=field(1.39f*x,1.23f*y,k+497u);
    Field wave=field(x*5.63f-.91f*y,y*3.91f+1.31f*x,k+536u);
    float wx=wave.dx*5.63f+wave.dy*1.31f;
    float wy=-wave.dx*.91f+wave.dy*3.91f;
    float a=.0062f*resolved(fp,.72f);
    float b=.00191f*resolved(fp,.164f);
    float c=.000024f*resolved(fp,.038f);
    float phase=163.f*x+21.3f*y+6.1f*wave.value;
    float stria=c*sinf(phase);
    float dx=a*1.39f*bow.dx+b*wx+stria*(163.f+6.1f*wx);
    float dy=a*1.23f*bow.dy+b*wy+stria*(21.3f+6.1f*wy);
    s.height=a*(bow.value-.5f)+b*(wave.value-.5f)-c*cosf(phase);
    s.normal=bump(N,p,dx,dy);
    float dust=grain(x,y*.183f,11.6f,fp,k+162u);
    s.roughness=.105f+.052f*dust+.032f*(1.f-resolved(fp,.164f));
    s.f0=grey(.0422f);
    return s;
}
// Residual striations for a sheet whose 6 x 8 or finer installed mesh
// already carries both the setting angle and the main crown or cylinder
// wave. The carrier frequency is above the nominal grid Nyquist. Its
// phase wanders with the pull. Differentiate the displaced phase and its
// envelope to avoid grazing sparkle from independent normal perturbation.
M48 Field drawnCord(float x,float y,float fx,float fy,float fp,unsigned k){
    float f2=fx*fx+fy*fy;
    float attenuation=expf(-1.64493407f*fp*fp*f2);
    Field r={0.f,0.f,0.f};
    if(attenuation<1.e-6f)return r;
    float rate=.227f*sqrtf(f2);
    Field curl=field(rate*x,rate*y,k);
    float phase=6.28318531f*fract1(x*fx+y*fy)+6.89f*curl.value;
    float w=sinf(phase),q=cosf(phase);
    Field flow=field(.61f*rate*x,.61f*rate*y,k+41u);
    float gain=attenuation*(.43f+1.14f*flow.value);
    float d=attenuation*.6954f*rate*w;
    r.value=gain*w;
    r.dx=gain*q*(6.28318531f*fx+6.89f*rate*curl.dx)+d*flow.dx;
    r.dy=gain*q*(6.28318531f*fy+6.89f*rate*curl.dy)+d*flow.dy;
    return r;
}
M48 Surface resolvedOptic(Plane p,float3 N,float fp,unsigned k,float x0,float y0){
    Surface s=plain(N,grey(0.f));
    float x=p.x-x0,y=p.y-y0;
    // Approximate continuation below the grid, not a measurement of
    // a surviving pane. RMS relief is about 13 micrometres.
    Field a=drawnCord(x,y,14.67f,2.38f,fp,k+1103u);
    Field b=drawnCord(x,y,-3.57f,21.91f,fp,k+2183u);
    Field c=drawnCord(x,y,42.78f,-4.13f,fp,k+1607u);
    const float h=.0000148f,g=.0000089f,m=.0000031f;
    s.height=h*a.value+g*b.value+m*c.value;
    s.normal=bump(N,p,h*a.dx+g*b.dx+m*c.dx,h*a.dy+g*b.dy+m*c.dy);
    float dust=grain(x,y*.183f,11.6f,fp,k+162u);
    float base=.084f+.044f*dust;
    // Variance transferred out of the resolved slope distribution.
    float loss=1.f-expf(-3.28986813f*fp*fp*504.f);
    s.roughness=sqrtf(sqrtf(sq(sq(base))+.00000128f*loss));
    s.f0=grey(.0422f);
    return s;
}
// Distances to the four *visible* putty edges in metres. Supply them
// from the individual light, including the true bar and rail overlaps.
struct PaneEdges {float left,right,bottom,top;};
M48 float dustTail(float x,float w,float fp){
    float half=.5f*fmaxf(.0002f,fp);
    float a=fmaxf(x-half,0.f),b=fmaxf(0.f,x)+half;
    return w*(expf(-a/w)-expf(-b/w))/(b-a);
}
M48 float edgeDust(PaneEdges e,Plane p,float fp,unsigned k){
    float d=fminf(e.left,e.right);
    if(fminf(d,fminf(e.top,e.bottom))>.126f+fp)return 0.f;
    float side=dustTail(d,.0062f,fp);
    float low=dustTail(e.bottom,.0147f,fp);
    float high=dustTail(e.top,.0071f,fp);
    float rub=grain(p.x,p.y*.53f,28.7f,fp,k+829u);
    float grains=grain(p.x,p.y,136.f,fp,k+27u);
    float carry=fmaxf(0.f,.74f+.77f*rub+.41f*grains);
    return sat((.31f*side+.52f*low+.22f*high+.54f*side*low)*carry);
}
struct Pane {float3 normal,R,T;float probability,roughness;};
M48 Pane paneTransport(Surface s,Plane p,float sign,float3 V,float fp,unsigned seed,float remain){
    float mu=sat(fabsf(dp(s.normal,V)));
    float eta=1.517f;
    float ct=sqrtf(fmaxf(0.f,1.f-(1.f-mu*mu)/sq(eta)));
    float rs=sq((mu-eta*ct)/(mu+eta*ct)),rp=sq((eta*mu-ct)/(eta*mu+ct));
    // Modelled 3 mm glass, weak iron absorption and local dust.
    float ell=.003f/ct;
    float dust=grain(p.x,p.y*.21f,12.f,fp,seed+83u);
    float mineral=grain(p.x,p.y,65.f,fp,seed+813u);
    float pass=remain*(1.f-.042f*ramp(.027f,.46f,dust+.49f*mineral));
    SheetBand r=slabBand(rs,rp,pass*expf(-3.8f*ell));
    SheetBand g=slabBand(rs,rp,pass*expf(-1.71f*ell));
    SheetBand b=slabBand(rs,rp,pass*expf(-3.2f*ell));
    Pane q;
    q.normal=scale(s.normal,sign);
    q.R=rgb(r.reflectance,g.reflectance,b.reflectance);
    q.T=rgb(r.transmittance,g.transmittance,b.transmittance);
    q.probability=luma(q.R)/fmaxf(1.e-8f,luma(add(q.R,q.T)));
    q.roughness=s.roughness;
    return q;
}
// Valid on either side of a single triangle skin. V points to the previous
// vertex. Draw reflection with probability p, weight R/p. Transmit along
// -V, weight T/(1-p). Shadow connections receive T along the same line.
M48 Pane thinPane(float3 P,float3 N,float3 V,float fp,unsigned seed=0u){
    bool end=fabsf(N.x)>.92f;
    float sign=(end?N.x:N.z)<0.f?-1.f:1.f;
    float3 outward=scale(N,sign);
    Plane p=plane(P,outward);
    Surface s;
    if(P.z>0.f){
        // The boat can be viewed from either bank. Key opposite
        // physical walls independently of which face is being traced.
        unsigned key=seed+(end?(P.x>46.5f?5301u:237u):(P.z>12.f?951u:792u));
        s=streetOptic(p,outward,fp,key,end?12.f:46.5f,9.f);
    }else if(streetSheet(6,P,N))s=streetOptic(p,outward,fp,seed);
    else s=sash(p,outward,V,grey(0.f),fp,seed);
    return paneTransport(s,p,sign,V,fp,seed,1.f);
}
// Actual bowed panes. Both paths must use the same normal, footprint,
// seed and border convention. No inferred grid is introduced when the
// caller has no light-local edge distances.
M48 Pane resolvedSheet(float3 P,float3 N,float3 V,float fp,unsigned seed,PaneEdges e,bool hasEdges){
    bool end=fabsf(N.x)>.92f;
    float sign=(end?N.x:N.z)<0.f?-1.f:1.f;
    float3 outward=scale(N,sign);
    Plane p=plane(P,outward);
    bool ship=P.z>0.f,street=P.x<0.f;
    unsigned key=seed+(ship?(end?(P.x>46.5f?5301u:237u):(P.z>12.f?951u:792u)):street?4021u:741u);
    float x0=ship?(end?12.f:46.5f):(street?-240.f:74.f);
    float y0=ship?9.f:(street?32.f:21.f);
    Surface s=resolvedOptic(p,outward,fp,key,x0,y0);
    float sediment=hasEdges?edgeDust(e,p,fp,key):0.f;
    s.roughness+=.142f*sediment;
    return paneTransport(s,p,sign,V,fp,seed,expf(-.283f*sediment));
}
M48 Pane thinResolvedPane(float3 P,float3 N,float3 V,float fp,unsigned seed=0u){
    PaneEdges edges={0.f,0.f,0.f,0.f};
    return resolvedSheet(P,N,V,fp,seed,edges,false);
}
M48 Pane thinResolvedPane(float3 P,float3 N,float3 V,float fp,unsigned seed,PaneEdges edges){
    return resolvedSheet(P,N,V,fp,seed,edges,true);
}
}
