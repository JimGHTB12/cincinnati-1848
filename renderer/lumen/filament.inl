#pragma once
// A real swept strand supplies both principal directions and its optical
// thickness. No body charts, height-field displacement or weave are sampled
// on the swept surface. Coefficients describe a bundle of unresolved cells.
namespace filament {
struct Frame{
 V t,b,n;
 float along,across,eta,through;
};
RT_DEVICE Frame basis(V n,V tangent,float radius,U kind){
 V t=tangent-n*dot(n,tangent);
 float lt=dot(t,t);
 // Round tips approach local isotropy.
 t=lt>1.e-8f?unit(t):unit(cross(fabsf(n.z)<.95f?Z:X,n));
 bool animal=kind==23||kind==21||kind==22;
 float transverse=animal?.210f:.332f;
 float axial=mix(transverse,animal?.064f:.128f,sat(lt));
 float chord=2.f*fmaxf(radius,0.f);
 // Two-stream flux split. Scattering progressively erases illumination
 // from behind a thicker bundle. The same expression is used by NEE
 // and by Russian-roulette selection of the exit side.
 float opposite=.5f*expf(-chord*(animal?9850.f:4950.f));
 return {t,cross(n,t),n,axial,transverse,animal?1.55f:1.53f,opposite};
}
RT_DEVICE float fresnel(float cosi,float eta){
 float c=sat(cosi);
 float z=sqrtf(sq(eta)-1.f+c*c);
 float a=sq((c-z)/(c+z)),b=sq((sq(eta)*c-z)/(sq(eta)*c+z));
 return .5f*(a+b);
}
RT_DEVICE float lambda(const Frame& f,V w){
 float t=dot(w,f.t)*f.along,b=dot(w,f.b)*f.across;
 return .5f*(sqrtf(1.f+(t*t+b*b)/fmaxf(1.e-16f,sq(dot(w,f.n))))-1.f);
}
RT_DEVICE float ndfPi(const Frame& f,V h){
 float a=dot(f.t,h)/f.along,b=dot(f.b,h)/f.across;
 float q=sq(a)+sq(b)+sq(dot(f.n,h));
 return 1.f/(f.along*f.across*q*q);
}
RT_DEVICE V direct(const Frame& f,V w,V l,V pigment){
 float nv=dot(w,f.n),nl=dot(l,f.n);
 if(nv<=0)return V(0);
 V total=pigment*((1-fresnel(nv,f.eta))*(1-fresnel(fabsf(nl),f.eta))*
                  (nl<0?f.through:1-f.through)*fabsf(nl));
 if(nl<=0)return total;
 V h=unit(l+w);
 return total+V(fresnel(dot(h,l),f.eta)*ndfPi(f,h)/(4*nv*(1+lambda(f,w)+lambda(f,l))));
}
RT_DEVICE V sampleNormal(const Frame& f,V w,float u,float v){
 V a=unit(V(dot(w,f.t)*f.along,dot(w,f.b)*f.across,dot(w,f.n)));
 V t=a.z>.999999f?X:unit(V(-a.y,a.x,0)),b=cross(a,t);
 float phi=tau*u,rad=sqrtf(v),x=rad*cosf(phi);
 float y=mix(sqrtf(fmaxf(0,1-x*x)),rad*sinf(phi),.5f+.5f*a.z);
 V m=t*x+b*y+a*sqrtf(fmaxf(0,1-x*x-y*y));
 return unit(f.t*(f.along*m.x)+f.b*(f.across*m.y)+f.n*fmaxf(m.z,0.f));
}
RT_DEVICE bool draw(const Frame& f,V w,V pigment,float pick,float u,float v,V &l,V &weight){
 float nv=dot(w,f.n);
 if(nv<=0)return false;
 float F=fresnel(nv,f.eta);
 float spec=fminf(.9f,fmaxf(.12f,F/(F+(1-F)*max3(pigment)+.0001f)));
 if(pick<spec){
    V m=sampleNormal(f,w,u,v);
    l=m*(2*dot(m,w))-w;
    if(dot(f.n,l)<=0)return false;
    float a=1+lambda(f,w);
    weight=V(fresnel(dot(w,m),f.eta)*a/(spec*(a+lambda(f,l))));
 }else{
    float nl=sqrtf(1-v),phi=tau*u;
    bool back=(pick-spec)<(1-spec)*f.through;
    l=f.n*(back?-nl:nl)+(f.t*cosf(phi)+f.b*sinf(phi))*sqrtf(v);
    weight=pigment*((1-F)*(1-fresnel(nl,f.eta))/(1-spec));
 }
 return true;
}
}
