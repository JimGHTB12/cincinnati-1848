#pragma once
// The variance pilot uses an independent digital scramble. Its radiance
// never enters the image. Reusing the same samples to stop and to estimate
// path radiance would preferentially miss rare bright events.
Buffer pixelIndex,pilotBuffer,binCounters;
constexpr int BINS=10;
float allowedNoise=0.f;
int minimumSamples=8;
float meanSamples=0;
extern "C" void adaptive(float tolerance,int minSpp){allowedNoise=tolerance;minimumSamples=minSpp;}
extern "C" float sampleMean(){return meanSamples;}
__global__ void triage(const Pilot*stats,U* indices,U*histogram,int w,int h,int low,int high,float tolerance){
 int x=blockIdx.x*16+threadIdx.x,y=blockIdx.y*16+threadIdx.y;
 if(x>=w||y>=h)return;
 int id=x+w*y;
 Pilot p=stats[id];
 // Estimate residuals in display-linear luminance, with a reduced
 // indirect contribution only where it will actually be reconstructed.
 float signal=fmaxf(.00004f,p.mean);
 float sensitivity=tolerance*(.58f*sqrtf(signal)+.88f*signal+.035f);
 float variance=fmaxf(.117f*p.var,p.var-.83f*p.indirect);
 float target=variance/(sensitivity*sensitivity);
 // Look across immediate neighbours as a safeguard for fine rigging,
 // grazing surfaces and moving boundaries missed by the small pilot.
 float risk=0;
 for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++){
   if(x+k<0||x+k>=w||y+j<0||y+j>=h)continue;
   Pilot q=stats[id+w*j+k];
   float spread=.27f*fmaxf(.117f*q.var,q.var-.83f*q.indirect);
   float error=sq(q.mean-p.mean)-.2f*(q.var+p.var);
   risk=fmaxf(risk,fmaxf(spread,.057f*error));
 }
 target=fmaxf(target,risk/(sensitivity*sensitivity));
 if(p.edge>0)target=fmaxf(.68f*high,target);
 int bin=0;
 while(bin<BINS-1&&(low<<bin)<high&&(low<<bin)<target)++bin;
 U dest=atomicAdd(histogram+bin,1u);
 indices[bin*w*h+dest]=id;
}
void traceBatch(Scene &s,U w,U h){
 sceneGPU.put(&s,sizeof(s));
 O(optixLaunch(pipeRT,0,sceneGPU.d,sizeof(s),&sbt,w,h,1));
}
void sampleImage(Scene&s){
 s.indices=nullptr;s.pilot=nullptr;
 int full=s.spp,low=min(full,minimumSamples),pix=s.w*s.h;
 meanSamples=full;s.taskCount=pix;
 if(allowedNoise<=0||full<=low){traceBatch(s,s.w,s.h);return;}
 pilotBuffer.reserve(size_t(pix)*sizeof(Pilot));binCounters.reserve(BINS*4);
 int levels=1;while(levels<BINS&&(low<<(levels-1))<full)levels++;
 pixelIndex.reserve(size_t(pix)*levels*sizeof(U));
 CU(cudaMemset((void*)binCounters.d,0,BINS*4));
 s.pilot=(Pilot*)pilotBuffer.d;s.spp=min(full,8);
 s.key^=0x77d1fa8bu;
 traceBatch(s,s.w,s.h);
 s.key^=0x77d1fa8bu;
 triage<<<dim3((s.w+15)/16,(s.h+15)/16),dim3(16,16)>>>(s.pilot,(U*)pixelIndex.d,(U*)binCounters.d,s.w,s.h,low,full,allowedNoise);
 U groups[BINS];CU(cudaMemcpy(groups,(void*)binCounters.d,sizeof(groups),cudaMemcpyDeviceToHost));
 s.pilot=nullptr;double samples=0,count=0;
 for(int i=0;i<levels;i++){
    if(!groups[i])continue;
    s.taskCount=groups[i];count+=s.taskCount;
    s.indices=(U*)pixelIndex.d+size_t(i)*pix;
    s.spp=min(full,low<<i);samples+=double(s.spp)*groups[i];
    U width=min(32768u,groups[i]);
    traceBatch(s,width,(groups[i]+width-1)/width);
 }
 if(count!=pix){fprintf(stderr,"Adaptive dispatch error\n");abort();}
 meanSamples=samples/pix;
 s.indices=nullptr;s.spp=full;
}
