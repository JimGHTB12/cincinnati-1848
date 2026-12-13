#pragma once
#include "guard.cuh"
// Differential path-radiance reconstruction. Never touch direct light, water,
// sky or emissive/scattering terms. Smooth only demodulated indirect light
// when a neighbour is consistent with the first-hit statistics.
__device__ V divide(V a,V b){return {a.x/b.x,a.y/b.y,a.z/b.z};}
__device__ float luma(V a){return dot(a,V(.22f,.69f,.09f));}
__global__ void resolveIndirect(V*film,Guide*guide,int w,int h,float angular){
 int x=blockIdx.x*16+threadIdx.x,y=blockIdx.y*16+threadIdx.y;
 if(x>=w||y>=h)return;int i=x+w*y;
 Guide g=guide[i];if(g.z<=0||g.noise<1e-11||dot(g.normal,g.normal)<.85f)return;
 V mod=sensor34::modulation(g.tint);
 V center=divide(g.light,mod);
 V sum=center;float total=1;
 float mc=sq(luma(mod));
 float sig2=g.noise/mc;
 float px=fmaxf(angular*g.z,.0001f);
 for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
 int d=k*k+j*j;if(d==0||d>12||x+k<0||x+k>=w||y+j<0||y+j>=h)continue;
 Guide nb=guide[i+j*w+k];if(nb.z<=0)continue;
 float angle=dot(nb.normal,g.normal);
 float zerr=fabsf(nb.z-g.z)/px;
 float confidence=sensor34::confidence(g.normal,nb.normal,zerr);if(confidence<=0)continue;
 V other=sensor34::modulation(nb.tint);
 V v=divide(nb.light,other);
 V delta=center-v;
 float color=dot(delta,delta)/(3*(sig2+nb.noise/sq(luma(other)))+.000003f);
 V dr=divide(g.tint-nb.tint,mod+other);
 float cost=.175f*d+dot(dr,dr)*12+fmaxf(0,1-angle)*38+.056f*zerr+.27f*color;
 float wgt=confidence*expf(-cost);
 sum+=v*wgt;total+=wgt;
 }
 V clean=mod*(sum/total);
 film[i]+=(clean-g.light)*.965f;
}
