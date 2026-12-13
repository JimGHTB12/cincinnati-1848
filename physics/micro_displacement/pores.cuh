#pragma once
// Continuation below a 1.95 mm sample pitch. Only slope statistics can
// be extrapolated. No individual grain position is recovered from a scan.
namespace md25 {
struct Pores {
    float h,dx,dy,contrast,pit;
};
// Bounded scattered hollows with a shallow shoulder, and exposed grains
// of sand in lime. Evaluate a compact analytic profile, including its
// derivative. The lookup square covers every centre inside the support.
MD25_FN Pores aggregates(float x,float y,float fp,unsigned seed,bool mortar){
    using namespace mat1848;
    float rate=mortar?511.f:449.f;
    float u=x*rate,v=y*rate;
    int a=int(floorf(u-.5f)),b=int(floorf(v-.5f));
    Pores out={};
    for(int iy=b;iy<=b+1;iy++)for(int ix=a;ix<=a+1;ix++){
        float X=u-ix-dice(ix,iy,seed+7),Y=v-iy-dice(ix,iy,seed+13);
        if(X*X+Y*Y>=.25f)continue;
        float m=dice(ix,iy,seed+43);
        if(m<(mortar?.094f:.28f))continue;
        float size=dice(ix,iy,seed+23);
        float radius=.106f+.374f*size*size;
        float wide=radius*(.34f+.64f*dice(ix,iy,seed+29));
        // Convolve second moments with a square pixel and conserve area.
        // The support never crosses the half-cell limit at large footprints.
        float spread=.83333333f*sqr(fp*rate);
        float rx=fminf(.25f,radius*radius+spread),ry=fminf(.25f,wide*wide+spread);
        if(X*X+Y*Y>=rx)continue;
        float ex=2.f*dice(ix,iy,seed+61)-1.f,ey=1.f-fabsf(ex);
        if(!mortar)ey*=.60f;
        float inv=1.f/sqrtf(sqr(ex)+sqr(ey));
        ex*=inv;ey*=inv;
        float U=X*ex+Y*ey,V=Y*ex-X*ey;
        float q=U*U/rx+V*V/ry;
        if(q>=1.f)continue;
        float keep=radius*wide/sqrtf(rx*ry);
        bool sand=mortar&&m>.59f;
        float r=1.f-q;
        float depth=(.000072f+.000121f*size)*(.55f+.83f*dice(ix,iy,seed+47));
        float coeff=keep*depth*(sand?.84f:-1.f);
        // Cubic foot, zero edge slope. Ring radius follows the pit.
        float rim=sand?.61f:2.56f;
        float profile=r*r*r*(1.f-rim*q);
        float deriv=-2.f*coeff*rate*r*r*(3.f+rim-4.f*rim*q);
        out.h+=coeff*profile;
        out.dx+=deriv*(U*ex/rx-V*ey/ry);
        out.dy+=deriv*(U*ey/rx+V*ex/ry);
        out.contrast+=keep*(sand?.16f:-.21f)*r*r*r;
        if(!sand)out.pit=fmaxf(out.pit,keep*r*r*r);
    }
    return out;
}
// Noncommensurate grain directions on independently warped coordinates.
// Carry the warp Jacobian through to the normal so the relief is integrable.
MD25_FN Pores pores(float x,float y,float fp,unsigned seed,bool mortar){
    using namespace mat1848;
    float w=resolved(fp,.00142f);
    if(w<=0.f)return {};
    seed+=mortar?0x3d72b147u:0x7fd6b29u;
    Field p=scanJet(83.f*x,83.f*y,seed+413);
    Field q=scanJet(61.f*x,61.f*y,seed+823);
    float u=x+.00038f*p.value,v=y+.00047f*q.value;
    float ux=1.f+.03154f*p.dx,uy=.03154f*p.dy;
    float vx=.02867f*q.dx,vy=1.f+.02867f*q.dy;
    Field a=scanJet(429.f*u+233.f*v,514.f*v-186.f*u,seed+971);
    Field b=scanJet(961.f*u-512.f*v,849.f*v+484.f*u,seed+981);
    Field c=scanJet(609.f*u+1937.f*v,711.f*v-1751.f*u,seed+991);
    float f=resolved(fp,.00084f),g=resolved(fp,.000452f);
    // A gentle envelope avoids bands that alternate between bare and
    // heavily peppered. The hash keys separate clay from lime at seams.
    float scale=.89f+.105f*q.value+.071f*p.value;
    Pores r=aggregates(u,v,fp,seed+341,mortar);
    float h=.000020f*a.value+.0000135f*f*b.value+.0000084f*g*c.value+r.h;
    float du=.000020f*(429.f*a.dx-186.f*a.dy)+.0000135f*f*(961.f*b.dx+484.f*b.dy)
            +.0000084f*g*(609.f*c.dx-1751.f*c.dy)+r.dx;
    float dv=.000020f*(233.f*a.dx+514.f*a.dy)+.0000135f*f*(849.f*b.dy-512.f*b.dx)
            +.0000084f*g*(1937.f*c.dx+711.f*c.dy)+r.dy;
    float dx=scale*(du*ux+dv*vx)+h*(6.405f*q.dx+5.893f*p.dx);
    float dy=scale*(du*uy+dv*vy)+h*(6.405f*q.dy+5.893f*p.dy);
    float contrast=scale*(.029f*a.value+.031f*f*b.value+.033f*g*c.value+r.contrast);
#ifdef MD25_UNCALIBRATED
    float amp=w;
#else
    float amp=w*(mortar?1.23112429f:1.05979786f);
#endif
    return {amp*scale*h,amp*dx,amp*dy,amp*contrast,clamp01(w*scale*r.pit)};
}
MD25_FN void addPores(mat1848::Surface& s,mat1848::Plane pl,float3 n,float3 v,float3 l,
                       float fp,unsigned seed,bool mortar,Transfer& hit){
    using namespace mat1848;
    float nv=dp(n,v);
    if(fp>=.000994f||nv<=.055f)return;
    float x=pl.x,y=pl.y;
    auto a=pores(x,y,fp,seed,mortar);
    float u=dp(pl.u,v)/nv-dp(pl.u,n),b=dp(pl.v,v)/nv-dp(pl.v,n);
    float w=smooth((nv-.055f)/.12f);
    float z=w*a.h/fmaxf(.66f,1.f-u*a.dx-b*a.dy);
    x+=u*z;y+=b*z;
    auto r=pores(x,y,fp,seed,mortar);
    s.albedo=clamp3(scale(s.albedo,fmaxf(.2f,1.f+w*r.contrast)));
    float3 grad=add(scale(pl.u,w*r.dx),scale(pl.v,w*r.dy));
    grad=add(grad,scale(n,-dp(n,grad)));
    s.normal=unit(add(s.normal,scale(grad,-dp(n,s.normal))));
    s.height+=w*r.h;hit.height+=w*r.h;hit.dt-=z/nv;
    hit.cavity=fmaxf(hit.cavity,w*r.pit);
    float nl=dp(n,l);
    if(nl>.01f&&nl<.51f&&r.pit>.045f){
        float d=.00036f;
        float lx=dp(pl.u,l)-nl*dp(pl.u,n),ly=dp(pl.v,l)-nl*dp(pl.v,n);
        float blocker=pores(x+d*lx,y+d*ly,fp,seed,mortar).h;
        hit.visibility*=smooth(.5f+(nl*d+w*(r.h-blocker))/(.00002f+.2f*fp));
    }
}
}
