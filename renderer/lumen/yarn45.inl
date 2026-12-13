#pragma once
// The two tangent vectors advance in metric UV, including chart handedness.
// Yarn centreline crimp and staple tilt follow Irawan & Marschner's
// decomposition. We integrate a finite footprint and use a normalized
// anisotropic visible-normal lobe in place of a singular fibre reflection.
namespace craft45 {
struct Layer {
 filament::Frame frame;
 V front,back; // diffuse reflected/transmitted budgets, before interface losses
};
RT_DEVICE V tangent(V n,V t){
 V q=t-n*dot(t,n);
 return dot(q,q)>1.e-9f?unit(q):unit(cross(fabsf(n.z)>.95f?X:Z,n));
}
RT_DEVICE Layer layer(V n,V t,float ax,float ay,float eta,V front,V back){
 t=tangent(n,t);
 return {{t,cross(n,t),n,ax,ay,eta,0},front,back};
}
RT_DEVICE V saturate(V c){return {sat(c.x),sat(c.y),sat(c.z)};}
struct Thread {float z,dx,dy,cover;};
RT_DEVICE Thread ellipse(float x,float radius,float height,float lift,float dlift){
 // Compressed oval section with a rounded, finite-slope shoulder.
 float u=x/radius,uu=sq(u);
 float cap=sqrtf(fmaxf(.025f,1.025f-uu));
 float mask=1.f-S(.84f,1.04f,fabsf(u));
 float z=lift+height*cap;
 float slope=-height*u/(radius*cap);
 // Remaining plies are visible in the trough, not a black background.
 return {mix(-height*1.65f,z,mask),slope*mask,dlift*mask,mask};
}
struct Yarn {V n,t;float gain,occlusion,height,resolution;};
RT_DEVICE Yarn weave(U k,V n,V t,V b,float x,float y,float fp){
 bool sack=k==10,wool=k==21;
 float px=sack?.00282f:(wool?.00048f:.000554f);
 float py=sack?.00314f:(wool?.00055f:.000735f);
 float visible=1.f-S(.15f,.67f,fp/px);
 if(visible<=0)return {n,t,1,1,0,0};
 // Smooth wandering pitch; correlated along the spun length. Do not
 // modulate the absolute frequency (which would stretch far from the seam).
 float u=x/px+.15f*mat1848::grain(x,.22f*y,16.f,fp,4521u);
 float v=y/py+.15f*mat1848::grain(y,.21f*x,19.f,fp,4523u);
 int i=int(floorf(u+.5f)),j=int(floorf(v+.5f));
 float a=u-i,c=v-j,parity=((i+j)&1)?-1.f:1.f;
 float rx=.456f+.049f*(mat1848::dice(i,3,457u)-.5f);
 float ry=.467f+.043f*(mat1848::dice(j,4,458u)-.5f);
 // 1/1 plain weave or 2/2 wool twill. The two centrelines oppose
 // each other at a crossing. Scale eccentricity for rectangular yarns.
 float freq=wool?.5f*pi:pi;
 float phase1=wool?freq*(i+v-.5f):pi*c;
 float phase2=wool?freq*(j+u-.5f):pi*a;
 float height=px*(sack?.114f:wool?.029f:.052f),lift=.78f*height*(wool?1.f:parity);
 Thread warp=ellipse(a,rx,height,lift*cosf(phase1),-freq*lift*sinf(phase1));
 Thread weft=ellipse(c,ry,height,-lift*cosf(phase2),freq*lift*sinf(phase2));
 float w=S(-.39f*height,.39f*height,warp.z-weft.z);
 float dx=mix(weft.dy,warp.dx,w)/px,dy=mix(weft.dx,warp.dy,w)/py;
 float open=(1-warp.cover)*(1-weft.cover);
 float top=mix(weft.z,warp.z,w);
 float trough=1-S(-.6f*height,.8f*height,top);
 float thin=1.f-S(.03f,.20f,fp/px);
 float fuzz=thin*mat1848::grain(x,y,3.7f/px,fp,451u);
 // Short staple fibres spin around the bent yarn. The tilt changes sign
 // with the spinning direction and attenuates at either shoulder.
 float tw=.31f*(1.f+.23f*sinf(2.3f*v+.42f*u));
 V warpT=b+t*(tw*sqrtf(sat(1-sq(a/rx))));
 V weftT=t-b*(tw*sqrtf(sat(1-sq(c/ry))));
 V normal=unit(n-(t*(dx+.09f*fuzz)+b*(dy-.06f*fuzz))*visible);
 float color=mix(mat1848::dice(3,j,151u),mat1848::dice(5,i,811u),w)-.5f;
 float gain=1+visible*((sack?.186f:.104f)*color+.136f*fuzz+.026f*(2*w-1));
 float occlusion=1-visible*((sack?.32f:.16f)*trough+.22f*open);
 return {normal,tangent(normal,mix(weftT,warpT,w)),gain,occlusion,top*visible,visible};
}
RT_DEVICE Layer textile(U k,V n,V t,V b,V dye,float x,float y,float fp,V eye){
 float mu=sat(dot(n,eye));
 float footprint=fp/sqrtf(fmaxf(.055f,mu));
 // When the geometric warp and weft are present, the supporting cloth
 // has an explicit +8 metre tag on V. Its orientationally averaged BSDF
 // remains visible in gaps. Do not draw a second weave underneath.
 bool physical=k==10 && y>7.f;
 Yarn a=physical?Yarn{n,t,1,1,0,0}:weave(k,n,t,b,x,y,footprint);
 if(a.resolution>0 && mu>.18f){
    // One bounded height correction for parallax in the folded chart.
    float reach=a.height/fmaxf(.32f,mu);
    a=weave(k,n,t,b,x+reach*dot(t,eye),y+reach*dot(b,eye),footprint);
 }
 V normal=dot(a.n,eye)>.012f?a.n:n;
 float thru=k==10?.121f:k==21?.039f:.153f;
 V pigment=saturate(dye*(a.gain*a.occlusion));
 // Average unresolved thread azimuths before they become an alias.
 float r=k==10?.49f:k==21?.58f:.39f;
 return layer(normal,a.t,r*(1-.42f*a.resolution),r*(1+.28f*a.resolution),
              k==21?1.55f:1.53f,pigment*(1-thru),pigment*thru);
}
RT_DEVICE Layer cable(V n,V t,V b,V dye,float arc,float turn,float fp,V eye){
 float fpStretched=fp/sqrtf(fmaxf(.09f,dot(n,eye)));
 float vis=1-S(.00027f,.00142f,fpStretched);
 // 3 main plies, 18 existing geometric ridges, 54 finer strands wound
 // against the lay. Circumferential terms are strictly periodic.
 float phase=tau*(54.f*turn+arc/.01745333f);
 float grain=vis*mat1848::grain(.19f*arc,sinf(tau*turn)*.016f,1240.f,fpStretched,415u);
 float groove=1-S(.02f,.52f,.5f+.5f*cosf(3*tau*turn));
 float slope=.108f*vis*sinf(phase)+.092f*grain;
 V micro=unit(n+b*slope+t*(.058f*grain));
 if(dot(micro,eye)<.01f)micro=n;
 // #17 pigment baked a second cavity shadow into the root. Restore
 // some of that already-occluded dye, never add an emissive floor.
 V base=saturate(dye*(1.f+.39f*groove+.088f*grain+.061f*vis*cosf(phase)));
 return layer(micro,t-b*.204f,.27f,.55f,1.53f,base,V(0));
}
RT_DEVICE void flux(float pigment,float thickness,float& R,float& T){
 // Finite Kubelka–Munk two-flux slab in units of scattering optical depth.
 // Infer K/S from an optically thick pigment. Compute only decaying terms.
 float rho=fminf(.94f,fmaxf(.006f,pigment));
 float b=.5f*(1/rho-rho);
 float e=expf(-b*thickness);
 float inv=1.f/(1-sq(rho*e));
 R=rho*(1-e*e)*inv;
 T=(1-rho*rho)*e*inv;
}
RT_DEVICE Layer leaf(V n,V t,V dye,float rough){
 V R,T;
 // Broadleaf mesophyll and thin cuticular interface. The high absorption
 // on either side of green also changes transmitted colour, per channel.
 flux(dye.x,.54f,R.x,T.x);
 flux(dye.y,.50f,R.y,T.y);
 flux(dye.z,.60f,R.z,T.z);
 float r=.155f+.16f*rough;
 return layer(n,t,r,r,1.415f,R,T);
}
RT_DEVICE V evaluate(const Layer& s,V eye,V l){
 const auto& f=s.frame;
 float nl=dot(l,f.n),nv=dot(eye,f.n);
 if(nv<=0)return V(0);
 float attenuation=(1-filament::fresnel(nv,f.eta))*(1-filament::fresnel(fabsf(nl),f.eta));
 V light=(nl<0?s.back:s.front)*(attenuation*fabsf(nl));
 if(nl<=0)return light;
 V h=unit(l+eye);
 float g=1+filament::lambda(f,eye)+filament::lambda(f,l);
 return light+V(filament::fresnel(dot(h,l),f.eta)*filament::ndfPi(f,h)/(4*nv*g));
}
RT_DEVICE bool draw(const Layer& s,V eye,float choose,float u,float v,V& l,V& weight){
 const auto& f=s.frame;
 float nv=dot(eye,f.n);
 if(nv<=0)return false;
 float F=filament::fresnel(nv,f.eta);
 float a=max3(s.front),b=max3(s.back);
 float spec=fminf(.86f,fmaxf(.115f,F/(F+(1-F)*(a+b)+1.e-5f)));
 if(choose<spec){
    V m=filament::sampleNormal(f,eye,u,v);
    l=m*(2*dot(m,eye))-eye;
    if(dot(l,f.n)<=0)return false;
    float g=1+filament::lambda(f,eye);
    weight=V(filament::fresnel(dot(m,eye),f.eta)*g/((g+filament::lambda(f,l))*spec));
 }else{
    float p=b/(a+b+1.e-10f);
    bool opposite=choose-spec<(1-spec)*p;
    float nl=sqrtf(fmaxf(0,1-v)),phi=tau*u;
    l=f.n*(opposite?-nl:nl)+(f.t*cosf(phi)+f.b*sinf(phi))*sqrtf(v);
    float prob=(1-spec)*(opposite?p:1-p);
    if(prob<=0)return false;
    weight=(opposite?s.back:s.front)*((1-F)*(1-filament::fresnel(nl,f.eta))/prob);
 }
 return true;
}
}
