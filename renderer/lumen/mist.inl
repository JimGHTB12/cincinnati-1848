#pragma once
RT_DEVICE bool airborne(const Hit& h){return h.k>=37&&h.k<=41;}
// Airborne water, not an opaque material. Follow actual exit faces in closed
// beads. Small unresolved sheet fragments use the two-interface solution.
__device__ __noinline__ bool crossingDrop(Hit &h,V &o,V &d,V sun,float pixel,U&seed,V&weight,V&added){
 V p=o+d*h.d;
 V g=dot(h.ng,d)>0?-h.ng:h.ng;
 V n=dot(h.n,d)>0?-h.n:h.n;
 if(dot(g,n)<0)n=g;
 float fp=h.d*pixel;
 int phase=h.k>=39?h.k-39:1;
 if(phase==0){
   V advected=p+V(.62f*sc.time,-.029f*sc.time,0);
   float scale=.45f*(1-S(.0003f,.004f,fp));
   float u=noise(advected*306.f)-.5f,v=noise(advected*187.f+9.f)-.5f;
   V t=unit(n+V(u,.6f*u,v)*scale);
   if(dot(t,g)>.1f&&dot(t,d)<-.001f)n=t;
 }
 V r=reflect(d,n);
 if(dot(r,g)<.00001f){n=g;r=reflect(d,n);}
 float lit=blocked(p+sun*.00021f,sun,1200)?0.f:1.f;
 V beam=sunPower(p);
 if(sc.atmo){
    float3 tr;
    V glow=atm1848::transport(sc.atmo,toWorld(o),toWorld(d),h.d,rand1(seed),tr);
    added+=weight*glow;
    weight*=V(tr);
 }
 // Linear decomposition of the incoherent air/water/air boundary sum.
 V zero=0,one=1;
 V base=wm26::sprayLight(phase,d,n,sun,beam,zero,zero,lit,fp);
 V R=V(wm26::sprayLight(phase,d,n,sun,beam,one,zero,lit,fp))-base;
 V T=V(wm26::sprayLight(phase,d,n,sun,beam,zero,one,lit,fp))-base;
 added+=weight*base;
 float pr=fminf(.97f,fmaxf(.047f,max3(R)));
 if(rand1(seed)<pr){
   weight*=R/pr;
   d=r;o=p+g*.000115f;
 }else{
   weight*=T/(1.f-pr);
   if(phase==1){
      V inside=ohio::refractBelow(d,n);
      V a=p-g*.000062f;
      float dist=0;
      bool left=false;
      #pragma unroll 1
      for(int i=0;i<4;i++){
        Hit exit=trace(a,inside,.049f);
        if(exit.k!=h.k||exit.d>.048f)break;
        dist+=exit.d;a+=inside*exit.d;
        V gn=dot(exit.ng,inside)<0?exit.ng:-exit.ng;
        V back=dot(exit.n,inside)<0?exit.n:-exit.n;
        if(dot(back,gn)<0)back=gn;
        float nv=sat(-dot(back,inside));
        float disc=1.f-1.333f*1.333f*(1.f-nv*nv);
        if(disc>=0){
           V t=inside*1.333f+back*(1.333f*nv-sqrtf(disc));
           if(dot(t,gn)<0){d=unit(t);o=a-gn*.000106f;left=true;break;}
        }
        inside=reflect(inside,back);a+=gn*.000092f;
      }
      if(!left)o=p-g*.00016f;
      V absorption=wm26::absorption();
      if(h.k==37)absorption+=V(89.f,132.f,201.f);
      weight*=V(expf(-absorption.x*dist),expf(-absorption.y*dist),expf(-absorption.z*dist));
   }else{o=p-g*.00016f;}
 }
 h=trace(o,d);
 return max3(weight)>1.e-5f;
}
