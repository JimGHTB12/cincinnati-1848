#pragma once
#include "scan.cuh"
namespace mat1848 {
// One bounce through a porous surface plus the series of internally
// scattered returns. rho is dry diffuse albedo, r the trapped fraction.
M48 float poreReturn(float rho,float r){return rho*(1.f-r)/(1.f-r*rho);}
M48 float3 soaked(float3 dry,float porosity){
    float r=.58f*sat(porosity);
    return rgb(poreReturn(dry.x,r),poreReturn(dry.y,r),poreReturn(dry.z,r));
}
// The facade mesh supplies the actual block faces. Reuse only the
// rock surface, attenuated on dressed ashlar. No fictitious mortar.
M48 Surface ashlar(Plane p,float3 N,float3 base,float fp,unsigned k){
    Surface s=plain(N,base);
    Wear w=scanWear(14,p.x,p.y,fp,k);
    float m=grain(p.x,p.y,1.68f,fp,k+83u);
    float skim=grain(p.x,p.y*.12f,6.1f,fp,k+249u);
    float black=ramp(.17f,.55f,skim+.42f*m);
    float cut=ramp(-.00063f,-.00475f,w.h);
    s=substrate(s,p,w,.57f);
    s.albedo=clamp3(scale(s.albedo,(1.f+.135f*m-.143f*black)*(1.f-.107f*cut)));
    s.roughness=sat(s.roughness+.077f*cut+.052f*m);
    return s;
}
// Edge profiles, slate courses and laid shingles are explicit geometry.
// Shingles retain fibrous relief. Slate uses fine cleavage weathering,
// restricted to the face statistics of a separate roofing scan.
M48 Surface roofFace(float3 P,float3 N,float3 base,float fp,unsigned k,bool slate){
    Surface s=plain(N,base);
    Plane p=plane(P,N);
    float3 slope=add(rgb(0.f,-1.f,0.f),scale(N,N.y));
    if(dp(slope,slope)>.0001f){
        slope=unit(slope);
        float3 across=rgb(N.y*slope.z-N.z*slope.y,N.z*slope.x-N.x*slope.z,N.x*slope.y-N.y*slope.x);
        p.u=slope;p.v=across;p.x=dp(P,slope);p.y=dp(P,across);
    }
    float rake=grain(p.x*.183f,p.y,7.17f,fp,k+511u);
    float coal=grain(p.x,p.y,.92f,fp,k+49u);
    float downwash=ramp(.13f,.41f,rake-.28f*coal);
    Wear w=scanWear(slate?16:2,p.x,p.y,fp,k);
    if(slate)w.color=grey(luma(w.color));
    s=substrate(s,p,w,slate?.32f:.72f);
    s.albedo=clamp3(scale(s.albedo,1.f+.231f*coal+.134f*rake+.109f*downwash));
    s.roughness=sat((slate?.398f:.653f)+.217f*s.roughness+.14f*coal-.09f*downwash);
    s.f0=grey(slate?.047f:.04f);
    return s;
}
// Height above instantaneous water, wheel depression in m. geometry=true
// suppresses procedural joints where the mesh already contains individual stones.
M48 Surface levee(Plane p,float3 N,float3 base,float fp,unsigned k,float head,
                  float depression,bool mud,bool geometry,bool preDamp=false){
    Surface s=plain(N,base);
    float x=p.x,y=p.y;
    float silt=grain(x,y,1.7f,fp,k+5u);
    float sand=grain(x,y,79.f,fp,k+3u);
    float grit=grain(x,y,235.f,fp,k+47u);
    float facet=grain(x,y,15.f,fp,k+17u);
    float joint=0.f,stone=0.f,dx=0.f,dy=0.f,h=0.f;
    float detail=resolved(fp,.18f);
    if(!mud&&!geometry&&detail>0.f){
        float u=(x+.033f*silt+.009f*facet)/.24f;
        float v=(y+.018f*silt+.01f*facet)/.156f;
        int a=int(floorf(u)),b=int(floorf(v));
        float r1=20.f,r2=20.f,x1=0.f,y1=0.f,x2=0.f,y2=0.f;
        for(int j=b-1;j<=b+1;j++)for(int i=a-1;i<=a+1;i++){
            float X=u-(float(i)+.5f+.71f*(dice(i,j,k+53u)-.5f));
            float Y=v-(float(j)+.5f+.71f*(dice(i,j,k+67u)-.5f));
            float r=X*X+Y*Y;
            if(r<r1){
                r2=r1;x2=x1;y2=y1;
                r1=r;x1=X;y1=Y;stone=dice(i,j,k+103u)-.5f;
            }else if(r<r2){r2=r;x2=X;y2=Y;}
        }
        float gx=(x2-x1)/.24f,gy=(y2-y1)/.156f;
        float inv=1.f/sqrtf(gx*gx+gy*gy);
        float d=(r2-r1)*.5f*inv+.003f*sand;
        float w=.017f+fp*.65f;
        float t=sat((d+.2f*fp)/w);
        float edge=1.f-t*t*(3.f-2.f*t);
        joint=detail*edge;
        float slope=.011f*6.f*t*(1.f-t)/w;
        dx=detail*(gx*inv*slope-.066f*x1);
        dy=detail*(gy*inv*slope-.097f*y1);
        h=detail*(.012f*stone-.011f*edge-.0075f*r1);
    }
    Wear rock=scanWear(mud?15:1,x,y,fp,k);
    float hollow=ramp(-.00021f,-.00162f,rock.h);
    float pores=sat((mud?.85f:.57f)+.29f*silt+.27f*stone*detail+.29f*joint+.14f*hollow);
    float capillary=.056f+.34f*pores+.098f*silt;
    float bank=ramp(capillary+.21f,-.018f,head+h+rock.h);
    float rut=ramp(.006f,.041f,depression)*ramp(2.6f,.35f,head);
    float moisture=sat(bank+rut+.27f*joint*ramp(.95f,.11f,head));
    float film=ramp(.46f,.97f,moisture+.21f*joint-.23f*facet-.09f*sand);
    float3 dry=blend(base,rgb(.113f,.074f,.04f),.72f*joint);
    if(mud){
        dry=clamp3(scale(mul(dry,blend(grey(1.f),rock.color,.66f)),
                         1.f+.26f*silt+.18f*facet+.14f*sand+.12f*grit));
        h+=.74f*rock.h;
    }else{
        float fossil=ramp(1.13f,1.38f,rock.color.x+.13f*facet);
        dry=mul(dry,rock.color);
        dry=clamp3(scale(blend(dry,rgb(.58f,.515f,.422f),.087f*fossil),
                         1.f+.26f*silt+.21f*facet+.46f*stone*detail-.13f*hollow));
        h+=rock.h*(1.f-joint);
    }
    s.albedo=blend(dry,soaked(dry,pores),preDamp?rut:moisture);
    s.wet=film;
    float dryR=roughCore(rock.rough,rock.unresolved);
    s.roughness=sat(lerp1(dryR+.068f*silt-.19f*moisture,.083f+.048f*facet,film));
    s.f0=grey(lerp1(.043f,.02037f,film));
    s.height=h+.0021f*facet+(mud?.00084f*sand:0.f)-depression;
    s.ao=1.f-.36f*joint;
    float rough=1.f-.91f*film;
    s.normal=bump(N,p,rough*(dx+.16f*facet+(mud?.055f*sand+.74f*rock.dx:rock.dx)),
                  rough*(dy+(mud?.071f*grit-.09f*sand+.74f*rock.dy:rock.dy)));
    return s;
}
// Subpixel water-film coverage. Average the radiances of exposed grains
// and the coated interface instead of interpolating their GGX widths.
// Pore absorption is already in s.albedo. Use only for levee() results.
M48 float3 leveeBrdf(Surface s,float3 V,float3 L){
    if(s.wet<=0.f||s.wet>=1.f)return brdf(s,V,L);
    Surface dust=s,coat=s;
    dust.f0=grey(.043f);dust.roughness=.69f;
    coat.f0=grey(.02037f);coat.roughness=.083f;
    return blend(brdf(dust,V,L),brdf(coat,V,L),s.wet);
}
}
