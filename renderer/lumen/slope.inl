#pragma once
// Restore just the missing spatial variance of the time-dependent Fourier
// surface. We keep the resolved waves, displacements, wakes and menisci.
// The normal in the tracer has horizontal components (-h_x,+h_z).
namespace fetch48 {
RT_DEVICE V rotate(V k,float angle){
 // The packed off-diagonal uses north, the physical heading uses south.
 float s=sinf(angle),c=cosf(angle),t=2*s*c*k.y;
 return {c*c*k.x+s*s*k.z+t,s*c*(k.z-k.x)+(c*c-s*s)*k.y,s*s*k.x+c*c*k.z-t};
}
RT_DEVICE V missing(float fp,float shelter,float capillary,float4 response=make_float4(1,1,1,0)){
 float a=1.f-ohio::fade((fp-.28f)*.44f);
 float b=1.f-ohio::fade(fp*(33.f/26.71f));
 float c=1.f-ohio::fade(fp*(33.f/5.39f));
 float d=1.f-ohio::fade(fp*(33.f/1.073f));
 // Gradient second moments for this exact 18480924 spectrum after height
 // and bank interpolation. Order x*x, x*north, north*north; unit 1e-6.
 V s=V(175.149f,-71.384f,172.654f)*(1-a*a)+V(309.864f,-123.015f,325.137f)*(1-b*b);
 V shortGravity=V(259.982f,-103.928f,269.707f)*((1-c*c)*sq(response.x))
                +V(67.645f,-26.470f,68.873f)*((1-d*d)*sq(response.y));
 V film(5.07010051f,-3.96492030f,10.15415298f);
 if(fp<.004f){
   const V samples[10]={{0,0,0},{.027899f,-.006489f,.021479f},{.314833f,-.107469f,.209772f},
      {.889074f,-.446640f,.632036f},{1.684623f,-1.087462f,1.440025f},
      {3.337570f,-2.571057f,4.236918f},{4.443427f,-3.564856f,7.072294f},
      {4.942904f,-3.944908f,8.971719f},{5.061991f,-3.985802f,9.880749f},film};
   float u=fp<.001f?fp*4000:fp<.003f?2+fp*2000:5+fp*1000;
   int j=int(fminf(8.f,fmaxf(u,0.f)));
   film=mix(samples[j],samples[j+1],sat(u-j));
 }
 V skin=shortGravity*sq(shelter)+film*sq(capillary*response.z);
 return (s*sq(shelter)+rotate(skin,response.w))*1.e-6f;
}
RT_DEVICE float open(float u){return fminf(.9999999404f,fmaxf(u,0x1p-32f));}
RT_DEVICE float4 next(U& seed){
 float s=rand1(seed),t=rand1(seed),u=rand1(seed),v=rand1(seed);
 return make_float4(s,t,u,v);
}
// Gaussian slopes conditioned on projected visible area. Rotate a whitened
// pair so z controls the full projection a+b*z. Draw from a + b*max(z,0),
// a mixture of normal and positive Rayleigh. Reject the excess on z<0.
// Only the resolved crest can hide the outgoing segment, via waveCrossing.
RT_DEVICE V conditional(V n,V d,V cov,float4 random,U&seed){
 if(cov.x<1.e-13f||n.z<=0)return n;
 float xx=sqrtf(cov.x),xz=cov.y/xx,zz=sqrtf(fmaxf(0.f,cov.z-xz*xz));
 float wx=-(d.x*xx+d.y*xz),wy=-d.y*zz;
 float norm=sqrtf(wx*wx+wy*wy);
 float a=fmaxf(0.f,-dot(n,d)),b=norm*n.z;
 float extra=b*.39894228040143f;
 wx=norm>0?wx/norm:1;wy=norm>0?wy/norm:0;
 float z,p;
 #pragma unroll 1
 for(;;){
    float r=sqrtf(-2.f*logf(open(random.x)));
    if(random.z*(a+extra)<extra){
       z=r;p=sqrtf(-2.f*logf(open(random.y)))*cosf(tau*random.w);
       break;
    }
    z=r*cosf(tau*random.y);p=r*sinf(tau*random.y);
    if(a*random.w<=a+b*z)break;
    random=next(seed);
 }
 float g=wx*z-wy*p,h=wy*z+wx*p;
 return unit(n+V(xx*g,xz*g+zz*h,0)*n.z);
}
}
