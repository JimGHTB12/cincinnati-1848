#pragma once
#include <optix_stack_size.h>
#include <cstdlib>
#include <cstring>
// Host counters for allocation boundaries and timed accelerator work on stream 0.
// cudaMemGetInfo is device-wide. Keep the tracked Buffer counter separate.
namespace perf23 {
using Count=unsigned long long;
constexpr Count ceiling=55000000000ull;
enum Category {STATIC_GAS,MOTION_GAS,CURVE_GAS,CHILD_IAS,ROOT_IAS,CATEGORIES};
struct Span {Count count=0;double last=0,total=0,maximum=0;};
Span builds[CATEGORIES];
Count active=0,peak=0,devicePeak=0,total=0,readings=0,placements=0,largestChild=0;
U properties[4]={};
bool single=false,exclusiveLimit=false;
void sample(){
    size_t free,full;
    CU(cudaMemGetInfo(&free,&full));
    ++readings;total=full;devicePeak=std::max(devicePeak,Count(full-free));
}
void configure(OptixDeviceContext context){
    auto isOne=[](const char *key){auto val=std::getenv(key);return val&&std::strcmp(val,"1")==0;};
    single=isOne("CINE_SINGLE_LEVEL");exclusiveLimit=isOne("CINE_VRAM_STRICT");
    const OptixDeviceProperty ids[]={OPTIX_DEVICE_PROPERTY_LIMIT_MAX_PRIMITIVES_PER_GAS,
        OPTIX_DEVICE_PROPERTY_LIMIT_MAX_INSTANCES_PER_IAS,OPTIX_DEVICE_PROPERTY_LIMIT_MAX_INSTANCE_ID,
        OPTIX_DEVICE_PROPERTY_LIMIT_MAX_TRAVERSABLE_GRAPH_DEPTH};
    for(int i=0;i<4;i++)O(optixDeviceContextGetProperty(context,ids[i],properties+i,sizeof(U)));
    if(properties[3]<3)single=true;
    sample();
}
void allocate(size_t n){
    if(n>ceiling-active){fprintf(stderr,"Tracked allocation would exceed 55 GB\n");abort();}
    if(exclusiveLimit){
        size_t free,full;CU(cudaMemGetInfo(&free,&full));
        if(full-free+n>ceiling){fprintf(stderr,"Device allocation would exceed strict 55 GB ceiling\n");abort();}
    }
    active+=n;peak=std::max(peak,active);
}
void release(size_t n){if(n>active)abort();active-=n;}
struct Timer {
    cudaEvent_t first,last;
    Timer(){CU(cudaEventCreate(&first));CU(cudaEventCreate(&last));CU(cudaEventRecord(first));}
    void stop(int category){
        CU(cudaEventRecord(last));CU(cudaEventSynchronize(last));
        float ms;CU(cudaEventElapsedTime(&ms,first,last));
        auto &s=builds[category];s.count++;s.total+=ms;s.last=ms;s.maximum=std::max(s.maximum,double(ms));
        CU(cudaEventDestroy(first));CU(cudaEventDestroy(last));
    }
};
}
extern "C" void performance23(unsigned long long *x,double *ms){
    using namespace perf23;
    sample();
    x[0]=active;x[1]=peak;x[2]=devicePeak;x[3]=total;x[4]=readings;x[5]=placements;
    x[6]=largestChild;x[7]=single;x[8]=exclusiveLimit;
    for(int k=0;k<4;k++)x[9+k]=properties[k];
    for(int k=0;k<CATEGORIES;k++){
        x[13+k]=builds[k].count;
        ms[3*k]=builds[k].last;ms[3*k+1]=builds[k].total;ms[3*k+2]=builds[k].maximum;
    }
}
