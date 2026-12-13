#include <optix.h>
#include <optix_function_table_definition.h>
#include <optix_stubs.h>
#include <fstream>
#include <iostream>
#include <chrono>
#include "packets.h"
#define CU(call) do{auto err=(call);if(err){fprintf(stderr,"CUDA %d %s at %d\n",int(err),cudaGetErrorString(err),__LINE__);abort();}}while(0)
char logbuf[8192];size_t logsize;
#define O(call) do{logsize=8192;auto err=(call);if(err){fprintf(stderr,"Optix %d %s at %d %s\n",int(err),optixGetErrorName(err),__LINE__,logbuf);abort();}}while(0)
#include "fluids.cuh"
OptixDeviceContext ctx;
OptixPipeline pipeRT;
OptixShaderBindingTable sbt={};
#include "perf.cuh"
struct Buffer{
 CUdeviceptr d=0;size_t n=0;
 void release(){if(d){CU(cudaFree((void*)d));perf23::release(n);}d=0;n=0;}
 void reserve(size_t bytes){if(bytes>n){release();n=bytes+1024;perf23::allocate(n);CU(cudaMalloc((void**)&d,n));perf23::sample();}}
 void put(const void*ptr,size_t bytes){reserve(bytes);CU(cudaMemcpy((void*)d,ptr,bytes,cudaMemcpyHostToDevice));}
};
Buffer scratch,records,sceneGPU,output,triList;
void setup(){
 CU(cudaFree(0));O(optixInit());OptixDeviceContextOptions opts={};O(optixDeviceContextCreate(nullptr,&opts,&ctx));
 perf23::configure(ctx);
 ifstream f("ray.ptx");string code((istreambuf_iterator<char>(f)),{});if(!code.size())abort();
 OptixModule mod;OptixModuleCompileOptions mo={};OptixPipelineCompileOptions po={};po.traversableGraphFlags=perf23::single?OPTIX_TRAVERSABLE_GRAPH_FLAG_ALLOW_SINGLE_LEVEL_INSTANCING:OPTIX_TRAVERSABLE_GRAPH_FLAG_ALLOW_ANY;po.numPayloadValues=10;po.usesMotionBlur=1;po.numAttributeValues=2;po.pipelineLaunchParamsVariableName="sc";po.usesPrimitiveTypeFlags=OPTIX_PRIMITIVE_TYPE_FLAGS_TRIANGLE|OPTIX_PRIMITIVE_TYPE_FLAGS_ROUND_LINEAR|OPTIX_PRIMITIVE_TYPE_FLAGS_ROUND_CUBIC_BSPLINE;
 O(optixModuleCreate(ctx,&mo,&po,code.data(),code.size(),logbuf,&logsize,&mod));
 OptixProgramGroupDesc d[6]={};OptixProgramGroup groups[6];OptixProgramGroupOptions go={};
 d[0].kind=OPTIX_PROGRAM_GROUP_KIND_RAYGEN;d[0].raygen.module=mod;d[0].raygen.entryFunctionName="__raygen__film";
 d[1].kind=OPTIX_PROGRAM_GROUP_KIND_MISS;d[1].miss.module=mod;d[1].miss.entryFunctionName="__miss__air";
 d[2].kind=OPTIX_PROGRAM_GROUP_KIND_HITGROUP;d[2].hitgroup.moduleCH=mod;d[2].hitgroup.entryFunctionNameCH="__closesthit__hit";
 OptixModule builtin[3]={};
 for(int i=0;i<3;++i){
   OptixBuiltinISOptions curve={};
   curve.builtinISModuleType=i==0?OPTIX_PRIMITIVE_TYPE_ROUND_LINEAR:OPTIX_PRIMITIVE_TYPE_ROUND_CUBIC_BSPLINE;
   curve.usesMotionBlur=(i==2);
   curve.buildFlags=OPTIX_BUILD_FLAG_PREFER_FAST_TRACE;
   curve.curveEndcapFlags=OPTIX_CURVE_ENDCAP_DEFAULT;
   O(optixBuiltinISModuleGet(ctx,&mo,&po,&curve,&builtin[i]));
   auto &group=d[3+i];group.kind=OPTIX_PROGRAM_GROUP_KIND_HITGROUP;
   group.hitgroup.moduleIS=builtin[i];
   group.hitgroup.moduleCH=mod;group.hitgroup.entryFunctionNameCH=i==2?"__closesthit__movingFibre23":"__closesthit__fibre23";
 }
 O(optixProgramGroupCreate(ctx,d,6,&go,logbuf,&logsize,groups));
 OptixPipelineLinkOptions link={};link.maxTraceDepth=1;
 O(optixPipelineCreate(ctx,&po,&link,groups,6,logbuf,&logsize,&pipeRT));
 OptixStackSizes stack={};
 for(auto group:groups)O(optixUtilAccumulateStackSizes(group,&stack,pipeRT));
 U traversal=0,state=0,continuation=0;
 O(optixUtilComputeStackSizes(&stack,1,0,0,&traversal,&state,&continuation));
 O(optixPipelineSetStackSize(pipeRT,traversal,state,max(4096u,continuation),perf23::single?2:3));
 const int H=OPTIX_SBT_RECORD_HEADER_SIZE;
 alignas(OPTIX_SBT_RECORD_ALIGNMENT) char blob[6*H];
 for(int j=0;j<6;j++)O(optixSbtRecordPackHeader(groups[j],blob+j*H));
 records.put(blob,sizeof(blob));
 sbt.raygenRecord=records.d;sbt.missRecordBase=records.d+H;sbt.missRecordStrideInBytes=H;sbt.missRecordCount=1;
 sbt.hitgroupRecordBase=records.d+2*H;sbt.hitgroupRecordStrideInBytes=H;sbt.hitgroupRecordCount=4;
}
struct Accel{
 Buffer geo,acc;OptixTraversableHandle handle;
 void build(OptixBuildInput &input,bool fast=false,bool compact=false,int nkeys=1,int category=-1){
 OptixAccelBuildOptions opts={};opts.buildFlags=fast?OPTIX_BUILD_FLAG_PREFER_FAST_BUILD:OPTIX_BUILD_FLAG_PREFER_FAST_TRACE;opts.operation=OPTIX_BUILD_OPERATION_BUILD;
 if(nkeys>1)opts.motionOptions={static_cast<unsigned short>(nkeys),OPTIX_MOTION_FLAG_NONE,0.f,1.f};
 if(compact)opts.buildFlags|=OPTIX_BUILD_FLAG_ALLOW_COMPACTION;
 OptixAccelBufferSizes sizes;O(optixAccelComputeMemoryUsage(ctx,&opts,&input,1,&sizes));scratch.reserve(sizes.tempSizeInBytes);acc.reserve(sizes.outputSizeInBytes);
 Buffer size;
 if(compact)size.reserve(sizeof(uint64_t));
 OptixAccelEmitDesc emit={size.d,OPTIX_PROPERTY_TYPE_COMPACTED_SIZE};
 if(category<0)category=input.type==OPTIX_BUILD_INPUT_TYPE_INSTANCES?perf23::ROOT_IAS:(fast?perf23::MOTION_GAS:perf23::STATIC_GAS);
 perf23::Timer timer;
 O(optixAccelBuild(ctx,0,&opts,&input,1,scratch.d,scratch.n,acc.d,acc.n,&handle,compact?&emit:nullptr,compact?1:0));
 timer.stop(category);
 if(compact){
   uint64_t bytes=0;
   CU(cudaMemcpy(&bytes,(void*)size.d,sizeof(bytes),cudaMemcpyDeviceToHost));
   size.release();
   if(bytes && bytes<sizes.outputSizeInBytes){
     Buffer packed;packed.reserve(bytes);
     OptixTraversableHandle result;
     O(optixAccelCompact(ctx,0,handle,packed.d,packed.n,&result));
     CU(cudaStreamSynchronize(0));
     acc.release();acc=packed;handle=result;
   }
 }
 }
 Buffer verts;
 void make(Mesh &mesh,bool fast=false){
 auto &t=mesh.t;geo.put(t.data(),t.size()*sizeof(Tri));vector<V> v;v.reserve(3*t.size());
 for(auto &p:t){v.push_back(p.a);v.push_back(p.b);v.push_back(p.c);}
 verts.put(v.data(),v.size()*sizeof(V));OptixBuildInput input={};input.type=OPTIX_BUILD_INPUT_TYPE_TRIANGLES;auto &a=input.triangleArray;a.vertexFormat=OPTIX_VERTEX_FORMAT_FLOAT3;a.vertexBuffers=&verts.d;a.numVertices=v.size();a.vertexStrideInBytes=sizeof(V);U flags=OPTIX_GEOMETRY_FLAG_DISABLE_ANYHIT;a.flags=&flags;a.numSbtRecords=1;build(input,fast);}
};
Accel root;vector<Accel> geo;vector<Mesh*> models;
#include "geometry.cuh"
#include "bridge.cuh"
void assemble(Scene &sc){
 vector<OptixInstance> instances;vector<CUdeviceptr> triangles;
 for(int j=0;j<models.size();j++){
 auto&m=*models[j];if(m.t.empty())continue;
 if(j==2)sc.yawlID=triangles.size();
 if(!geo[j].geo.d||&m==&live)geo[j].make(m,&m==&live);
 auto &f=m.placement;OptixInstance inst={};
 float a[]={f.u.x,f.v.x,f.w.x,f.p.x,f.u.y,f.v.y,f.w.y,f.p.y,f.u.z,f.v.z,f.w.z,f.p.z};
 memcpy(inst.transform,a,sizeof(a));inst.instanceId=triangles.size();inst.visibilityMask=255;inst.traversableHandle=geo[j].handle;instances.push_back(inst);triangles.push_back(geo[j].geo.d);}
 addLayers(instances,triangles,sc);
 triList.put(triangles.data(),triangles.size()*8);sc.data=(Tri**)triList.d;
 if(instances.size()>perf23::properties[1])abort();
 root.geo.put(instances.data(),instances.size()*sizeof(OptixInstance));OptixBuildInput in={};in.type=OPTIX_BUILD_INPUT_TYPE_INSTANCES;in.instanceArray.instances=root.geo.d;in.instanceArray.numInstances=instances.size();root.build(in);sc.world=root.handle;
}
// Count active geometry from the actual host-side model and layer tables.
// trimYawl appends to yawl, so count it there once and never add key 0 twice.
extern "C" void geometryCounts23(unsigned long long *x){
    using Count=unsigned long long;
    Count builtin=0,dynamic=0,stored=0,effective=0,copies=0,templates=0,segments=0;
    for(auto *m:models){
        if(m==&live)dynamic+=m->t.size();
        else builtin+=m->t.size();
    }
    for(const auto &item:layers){
        const auto &e=item.second;
        if(!e.active)continue;
        if(e.changing23){dynamic+=e.triangles23;continue;}
        stored+=e.triangles23;
        effective+=e.triangles23*std::max(size_t(1),e.placements.size());
        if(!e.placements.empty()){++templates;copies+=e.placements.size();}
    }
    for(const auto &item:geometry23::fibres)if(item.second.degree)segments+=item.second.segments;
    x[0]=builtin;x[1]=stored;x[2]=builtin+stored;x[3]=builtin+effective;
    x[4]=dynamic;x[5]=builtin+effective+dynamic;x[6]=copies;x[7]=templates;x[8]=segments;
}
#include "world.h"
#include "../../modules/water_micro/cast_host.inl"
#include "../../modules/splash_caustics/director_host.inl"
#include "launch.cuh"
int main(int argc,char**argv){
 if(argc<7){cerr<<"render shot start count width height spp [quality] [directory]\n";return 1;}
 int shot=atoi(argv[1]),start=atoi(argv[2]),count=atoi(argv[3]);Scene s={};s.w=atoi(argv[4]);s.h=atoi(argv[5]);s.spp=atoi(argv[6]);s.quality=argc>7?atoi(argv[7]):1;
 setup();initFluids(s);makeWorld(s);models={&city,&live};for(auto &b:fleet)models.push_back(&b.model);geo.resize(models.size());
 size_t total=0;for(auto m:models)total+=m->t.size();fprintf(stderr,"%zu triangles\n",total);
 float el=41.58*pi/180,az=(223.17)*pi/180;s.sun={sinf(az)*cosf(el),cosf(az)*cosf(el),sinf(el)};
 vector<V> image(s.w*s.h);size_t bytes=image.size()*sizeof(V);output.reserve(bytes);s.out=(V*)output.d;
 for(int k=start;k<start+count;k++){
 auto begin=chrono::steady_clock::now();s.time=k/24.f;s.a=camera(shot,s.time-.0104);s.b=camera(shot,s.time+.0104);
 stepWorld(s,shot);waterStep(s.time);assemble(s);sceneGPU.put(&s,sizeof(s));
 O(optixLaunch(pipeRT,0,sceneGPU.d,sizeof(s),&sbt,s.w,s.h,1));
 CU(cudaMemcpy(image.data(),s.out,bytes,cudaMemcpyDeviceToHost));
 char path[500];sprintf(path,"%s/%02d_%05d.raw",argc>8?argv[8]:"../../director",shot,k);
 FILE*f=fopen(path,"wb");if(!f)abort();fwrite(image.data(),1,bytes,f);fclose(f);
 fprintf(stderr,"%s   %.3fs\n",path,chrono::duration<double>(chrono::steady_clock::now()-begin).count());
 }
}
