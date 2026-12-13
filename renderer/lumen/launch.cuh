#pragma once
#include "reconstruct.cuh"
#include "quadrature.cuh"
#include "wind_field.cuh"
#include "adaptive.cuh"
Buffer stats;
Scene frameScene={};
#include "pulses.cuh"
float shutterDuration=1.f/48;
extern "C" void waterVariance(int enable){frameScene.restoreSlopes=enable;}
extern "C" void opticalMode(int enableRooms,float duration){
 frameScene.rooms=enableRooms;shutterDuration=duration;
}
extern "C" void capture(float begin,float end,float up,const U *net,const float4 *ocular,U key) {
 auto &s=frameScene;
 s.startAzimuth=begin*pi/180;s.endAzimuth=end*pi/180;
 s.axisElevation=up*pi/180;s.net=net;s.ocular=ocular;s.key=key;
}
extern "C" void cameraTable(const Key* keys){memcpy(camkeys,keys,sizeof(camkeys));}
extern "C" void init(int builtin,int level){
 auto &s=frameScene;setup();initFluids(s);loadCam();s.quality=level;s.yawlID=-1;
 if(builtin&1){packets();for(auto&v:fleet)if(v.x<280)v.x+=60;if(builtin&8)fleet.erase(fleet.begin());}
 if(builtin&4)buildYawl();
 if(builtin&2)panel({-1000,0,0},X*2000,V(0,100,.148*100),M(0x998371,GROUND));
 models={&city,&live,&yawl};for(auto &b:fleet)models.push_back(&b.model);geo.resize(models.size());
 s.sun=unit(V(-.51177605,-.5455583,.66366514));
}
extern "C" void shoot(int frame,int w,int h,int samples,int offset,V *deviceOut,const void*river,const void*atm,float timeoffset,int shutterParts){
 auto &s=frameScene;s.w=w;s.h=h;s.spp=samples;s.out=deviceOut;s.offset=offset;
 if(s.quality>=2){stats.reserve(w*h*sizeof(Guide));s.filter=(Guide*)stats.d;}
 s.time=frame/24.f+timeoffset;s.atmo=atm;s.river=(const float4*)river;
 s.shutterStart=float(offset)/(samples*shutterParts);s.shutterScale=1.f/shutterParts;
 float dt=.5f*shutterDuration/shutterParts;s.a=productionCam(s.time-dt);s.b=productionCam(s.time+dt);
 airWater::update(s);
 quadrature(s);stepWorld(s,0);
 if(!yawl.t.empty()){
  auto& f=yawl.placement;s.origin=f.p;s.bow=f.u;s.port=f.v;s.up=f.w;
 }
 sc40::upload(s.time);
 if(!river)waterStep(s.time);assemble(s);
 const bool timing=std::getenv("CINE_TRACE_TIMES")!=nullptr;
 cudaEvent_t start{},traced{},done{};
 if(timing){
   CU(cudaEventCreate(&start));CU(cudaEventCreate(&traced));CU(cudaEventCreate(&done));
   CU(cudaEventRecord(start));
 }
 capturePulses(s);
 sampleImage(s);
 if(timing)CU(cudaEventRecord(traced));
 if(s.filter)resolveIndirect<<<dim3((w+15)/16,(h+15)/16),dim3(16,16)>>>(deviceOut,s.filter,w,h,s.a.width/w);
 if(timing)CU(cudaEventRecord(done));
 CU(cudaDeviceSynchronize());
 dumpPulses(s,frame);
 if(timing){
   float trace=0,filter=0;
   CU(cudaEventElapsedTime(&trace,start,traced));CU(cudaEventElapsedTime(&filter,traced,done));
   const int pilot=(allowedNoise>0 && samples>minimumSamples)?min(samples,8):0;
   fprintf(stderr,"TraceTime frame=%d w=%d h=%d spp=%d offset=%d parts=%d launch_ms=%.5f resolve_ms=%.5f final_spp=%.4f pilot_spp=%d\n",
           frame,w,h,samples,offset,shutterParts,trace,filter,meanSamples,pilot);
   CU(cudaEventDestroy(start));CU(cudaEventDestroy(traced));CU(cudaEventDestroy(done));
 }
}
#include "yawl45.h"
extern "C" void trimYawl(int nv,int nt,V *v,uint3 *f,uchar4 *c){
 size_t first=yawl.t.size();
 // Both mesh passes use the boat's local coordinates. Construct one GAS.
 for(int i=0;i<nt;i++){
   auto tri=f[i];auto metal=c[i];
   yawl.t.push_back({v[tri.x],v[tri.y],v[tri.z],U(metal.x)*65536+U(metal.y)*256+metal.z,metal.w,{{},{},{}}});
 }
 auto lay=yawl45::locate(nv,nt,f,c);
 if(lay.face>=0){
    vector<V> corners(yawl.t.size()*3,V(0));
    int count=yawl45::prepare(lay,v,yawl.t.data()+first,corners.data()+3*first);
    painterNormals45.put(corners.data(),corners.size()*sizeof(V));
    fprintf(stderr,"Painter45 prefix=%zu appended=%d %d x %d lay, %d smooth triangles, %zu bytes normals\n",
            first,nt,lay.rows,lay.width,count,corners.size()*sizeof(V));
 }
}
