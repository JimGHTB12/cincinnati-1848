#pragma once
// First-event importance sampling for indirect sunlight on the box camera.
// Local ENU axes, directions *towards* the next surface. Requires sash_full.inl.
// A shape guide only. Every sample still traces the authored moving mesh,
// tests real occlusion, and evaluates the active material and solar source.
namespace brass28 {
struct Lobe{V w;float sx,sy,mass;};
struct Frame{V a,e,b,n,sun;float d,z,sa,sx,sy;};
struct Lobes{Lobe tube,collar,front,shade,rim;float mass,prob;};
struct Result{V ray;float base,guidePi;};
RT_DEVICE V axis(){return unit(V(-.452004f,.892016f,0.f));}
RT_DEVICE bool region(V p,unsigned k){
 return (k==SKIN||k==TIMBER||k==PLANK||k==PAINT)
     &&fabsf(p.x-291.1f)<.386f&&fabsf(p.y+510.6f)<.386f&&fabsf(p.z-20.f)<.226f;
}
RT_DEVICE Lobe empty(){return {V(0),1,1,0};}
RT_DEVICE Lobe tube(const Frame& f){
 // Circular-cylinder solution. The profile gives a narrow circumferential
 // lobe with broader support along the drawtube. The hood is treated below.
 constexpr float R=.0525f;
 float d=f.d;
 if(d<=R+.00025f)return empty();
 float phi=atan2f(f.sy,f.sx),limit=acosf(R/d);
 if(fabsf(phi)>limit+1.569f)return empty();
 float angle=phi*(d-R)/(2*d-R);
 #pragma unroll 1
 for(int j=0;j<5;j++){
   float s=sinf(angle),c=cosf(angle);
   float g=2*angle+atan2f(R*s,d-R*c)-phi;
   float dg=2+(R*d*c-R*R)/fmaxf(1.e-10f,d*d+R*R-2*d*R*c);
   angle=fminf(limit,fmaxf(-limit,angle-g/dg));
 }
 float c=cosf(angle);
 V m=f.e*c+f.b*sinf(angle);
 float mu=dot(m,f.sun);
 V w=unit(f.sun-m*(2*mu));
 float l=sqrtf(fmaxf(0,d*d+R*R-2*d*R*c)/fmaxf(.001f,1-f.sa*f.sa));
 float z=f.z+l*f.sa;
 float reach=dot(f.n,w);
 if(z<-.09f||z>.142f||reach<-.175f||mu<=0)return empty();
 float rate=sat(reach*4+.185f)*((z>.019f||z<-.067f)?.28f:1.f);
 return {w,.098f*fmaxf(.37f,mu),fmaxf(.009f,.145f/(1+2*l/fmaxf(.002f,R*mu))),rate};
}
RT_DEVICE Lobe ring(const Frame& f,float z,float R,float prior,float spread=1.f){
 // For any turned profile the circumferential tangent must be perpendicular
 // to the half vector. Solve in sin(theta) in the receiver's radial frame.
 float d=f.d;
 if(d<R+.0001f)return empty();
 float limit=sqrtf(fmaxf(0,1-sq(R/d)));
 float a=z-f.z,d2=d*d+R*R+a*a;
 float h=f.sy*sqrtf(sq(d-R)+a*a)/d;
 #pragma unroll 1
 for(int j=0;j<5;j++){
   h=fmaxf(-limit,fminf(limit,h));
   float c=sqrtf(1-h*h);
   float e2=fmaxf(1.e-12f,d2-2*d*R*c);
   float w=d/sqrtf(e2);
   float g=(w+f.sx)*h-f.sy*c;
   float dg=w+f.sx+(f.sy-w*d*R*h/e2)*h/c;
   h-=g/fmaxf(.13f,dg);
 }
 if(fabsf(h)>limit+.08f)return empty();
 h=fmaxf(-limit,fminf(limit,h));
 V radial=f.e*sqrtf(1-h*h)+f.b*h;
 V q=radial*R+f.a*a-f.e*d;
 float l=sqrtf(dot(q,q));V w=q/l;
 float reach=dot(f.n,w),mu=.5f*dot(f.sun-w,radial);
 if(reach<-.15f||mu<.0125f||fabsf(dot(w,f.a))>.999999f)return empty();
 return {w,spread*fmaxf(.011f,fminf(.2f,.0034f/l)),
   fmaxf(.009f,.067f/(1+2*l/fmaxf(.002f,R*mu))),prior*sat(4*reach+.185f)};
}
RT_DEVICE Lobes proposal(V offset,V n,V sun,float seconds){
 V a=axis(),p=offset-V(291.1f,-510.6f,20.f);
 float z=dot(p,a);V radial=p-a*z;
 float d=sqrtf(dot(radial,radial));
 Lobe q=empty();
 if(d<.0526f||d>.38f)return {q,q,q,q,q,0,0};
 V e=radial/d,b=cross(a,e);
 Frame f{a,e,b,n,sun,d,z,dot(sun,a),dot(sun,e),dot(sun,b)};
 // The measured 11-tooth rack advances with the same eased rotation as
 // architecture.dynamic.rack(t). Only the three outer guides translate.
 float rack=-.00159687f*S(1.26f,1.56f,seconds);
 Lobe barrel=tube(f),collar=ring(f,.0116f,.0531f,.5f);
 Lobe front=ring(f,.0424f+rack,.0541f,.76f);
 Lobe shade=ring(f,.080f+rack,.0567f,.23f,2.95f);
 Lobe rim=ring(f,.0999f+rack,.058f,.21f);
 float m=barrel.mass+collar.mass+front.mass+shade.mass+rim.mass;
 return {barrel,collar,front,shade,rim,m,.29f*sat(m*1.41f)};
}
// An anisotropic Student density in the tangent plane. The central
// projection has Jacobian z^-3. Integrates to one on the front hemisphere.
RT_DEVICE float lobePi(Lobe g,V r){
 float z=dot(r,g.w);
 if(g.mass<=0||z<=0)return 0;
 V b=unit(cross(axis(),g.w)),t=cross(g.w,b);
 float d=sq(dot(t,r)/g.sx)+sq(dot(b,r)/g.sy)+z*z;
 return g.mass*z/(g.sx*g.sy*d*d);
}
RT_DEVICE float densityPi(const Lobes& g,V r){
 if(g.mass<=0)return 0;
 return (lobePi(g.tube,r)+lobePi(g.collar,r)+lobePi(g.front,r)
       +lobePi(g.shade,r)+lobePi(g.rim,r))*(g.prob/g.mass);
}
RT_DEVICE V sampleLobe(Lobe g,float u,float v){
 V b=unit(cross(axis(),g.w)),t=cross(g.w,b);
 float rad=sqrtf(u/fmaxf(1.e-12f,1-u));
 return unit(g.w+t*(g.sx*rad*cosf(tau*v))+b*(g.sy*rad*sinf(tau*v)));
}
RT_DEVICE Result draw(const Lobes& g,V n,V d,float rough,float sp,float choose,float u,float v){
 V r;
 if(choose<g.prob){
   float x=fminf(choose/g.prob,.99999988f)*g.mass;
   Lobe pick=g.tube;
   if(x>=g.tube.mass){x-=g.tube.mass;pick=g.collar;
    if(x>=g.collar.mass){x-=g.collar.mass;pick=g.front;
     if(x>=g.front.mass){x-=g.front.mass;pick=g.shade;
      if(x>=g.shade.mass)pick=g.rim;
     }
    }
   }
   // Roundoff at an exactly zero-weight trailing bin.
   if(!(pick.mass>0))pick=g.shade.mass>0?g.shade:g.front.mass>0?g.front:g.collar.mass>0?g.collar:g.tube;
   r=sampleLobe(pick,u,v);
 }else if(choose<g.prob+(1-g.prob)*sp)r=ggxDir(d,n,rough,u,v);
 else r=n*sqrtf(1-v)+around(n,cosf(tau*u),sinf(tau*u))*sqrtf(v);
 return {r,1-g.prob,densityPi(g,r)};
}
RT_DEVICE sash02::Terms balance(Result ray,V n,V d,float rough,float sp,float nv,float nd,V f0){
 V h=unit(ray.ray-d);
 float a2=sq(sq(rough)),lv=smithLambda(nv,a2),ll=smithLambda(nd,a2);
 float density=sash02::dPi(n,h,a2)/(4*nv*(1+lv));
 float pdfPi=ray.base*((1-sp)*nd+sp*density)+ray.guidePi;
 V F=mix(f0,V(1),pow5(1-sat(dot(h,-d))));
 return {F*(density*(1+lv)/((1+lv+ll)*pdfPi)),nd/pdfPi};
}
}
