#pragma once
// Stable repeated-object IDs are independent of the active motion/spray prefix.
// One tiny slot map may change per shutter. The large child IAS stays resident.
#include "herb46.cuh"
namespace geometry23 {
struct Batch {
    vector<OptixInstance> *items;
    int key; U slot;
};
unsigned long long revision=1;
map<int,int> herbs;
extern "C" void herbLayer46(int key,int family){
    if(family)herbs[key]=family;else herbs.erase(key);
    ++revision;
}
struct Forest {
    bool resident=false;
    Accel tree;
    Buffer templates,slots;
    vector<int> active;
    unsigned long long stamp=0;
    void emit(const vector<Batch>& groups,vector<OptixInstance>& top,Scene& sc){
        sc.placementTemplates=nullptr;sc.placementSlots=nullptr;
        size_t n=0;vector<U> rows;vector<int> keys;
        for(const auto &g:groups){n+=g.items->size();rows.push_back(g.slot);keys.push_back(g.key);}
        perf23::placements=n;
        if(!n)return;
        if(n>perf23::properties[1] || n+placementBase23-1>perf23::properties[2]){
            fprintf(stderr,"Too many placed instances (%zu)\n",n);abort();
        }
        if(stamp!=revision||keys!=active){
            vector<U> mapping;mapping.reserve(n);
            vector<OptixInstance> list;
            if(!perf23::single)list.reserve(n);
            for(U i=0;i<groups.size();++i){
                auto &items=*groups[i].items;
                for(auto &inst:items){
                    inst.instanceId=placementBase23+U(mapping.size());
                    mapping.push_back(i);
                }
                if(!perf23::single&&!herbs.count(groups[i].key))list.insert(list.end(),items.begin(),items.end());
            }
            templates.put(mapping.data(),mapping.size()*sizeof(U));
            resident=!list.empty();
            if(resident){
                tree.geo.put(list.data(),list.size()*sizeof(OptixInstance));
                OptixBuildInput in={};in.type=OPTIX_BUILD_INPUT_TYPE_INSTANCES;
                in.instanceArray.instances=tree.geo.d;in.instanceArray.numInstances=U(list.size());
                tree.build(in,false,false,1,perf23::CHILD_IAS);
                tree.geo.release();
                perf23::largestChild=std::max(perf23::largestChild,(unsigned long long)tree.acc.n);
            }
            stamp=revision;active=keys;
        }
        slots.put(rows.data(),rows.size()*sizeof(U));
        sc.placementSlots=(const U*)slots.d;
        sc.placementTemplates=(const U*)templates.d;
        if(perf23::single)top.reserve(top.size()+n);
        for(const auto &g:groups){
            auto found=herbs.find(g.key);
            if(found==herbs.end()){
                if(perf23::single)top.insert(top.end(),g.items->begin(),g.items->end());
                continue;
            }
            for(auto a:*g.items){
                herb46::bend(a,sc.time,found->second);
                top.push_back(a);
            }
        }
        if(resident){
            OptixInstance parent={};parent.transform[0]=parent.transform[5]=parent.transform[10]=1;
            parent.visibilityMask=255;parent.traversableHandle=tree.handle;
            top.push_back(parent);
        }
    }
} forest;
struct FibreLayer {
    Accel gas;Buffer axial,starts,pigments;
    int degree=0,keys=1;U segments=0;
};
map<int,FibreLayer> fibres;
Buffer descriptors;
bool appendFibres(vector<OptixInstance>& instances,Scene& sc){
    bool moving=false;
    vector<FibreData23> data;
    for(auto &entry:fibres){
        auto &f=entry.second;if(!f.degree)continue;
        OptixInstance inst={};
        inst.transform[0]=1;inst.transform[6]=-1;inst.transform[9]=1;
        inst.instanceId=U(data.size());inst.visibilityMask=255;
        moving|=f.keys>1;
        inst.sbtOffset=f.keys>1?3:(f.degree==1?1:2);inst.traversableHandle=f.gas.handle;
        instances.push_back(inst);
        data.push_back({(const float4*)f.gas.verts.d,(const float*)f.axial.d,(const U*)f.starts.d,
                        (const uchar4*)f.pigments.d});
    }
    sc.fibres23=nullptr;
    if(!data.empty()){
        descriptors.put(data.data(),data.size()*sizeof(FibreData23));
        sc.fibres23=(const FibreData23*)descriptors.d;
    }
    return moving;
}
}
static void buildFibre23(int key,int degree,int keys,int nv,int ns,const float4 *v,const float *arc,const U *starts,const uchar4 *pigment){
    auto &f=geometry23::fibres[key];
    if(!ns){f.degree=0;return;}
    if((degree!=1&&degree!=3)||ns<1||nv<=degree||U(ns)>perf23::properties[0])abort();
    f.degree=degree;f.keys=keys;f.segments=ns;
    f.gas.verts.put(v,sizeof(float4)*nv*keys);
    f.axial.put(arc,sizeof(float)*nv);
    f.starts.put(starts,sizeof(U)*ns);
    f.pigments.put(pigment,sizeof(uchar4)*ns);
    OptixBuildInput in={};in.type=OPTIX_BUILD_INPUT_TYPE_CURVES;
    auto &c=in.curveArray;
    c.curveType=degree==1?OPTIX_PRIMITIVE_TYPE_ROUND_LINEAR:OPTIX_PRIMITIVE_TYPE_ROUND_CUBIC_BSPLINE;
    c.numPrimitives=ns;c.numVertices=nv;
    CUdeviceptr points[3],radii[3];
    for(int j=0;j<keys;j++){
        points[j]=f.gas.verts.d+size_t(j)*nv*sizeof(float4);
        radii[j]=points[j]+3*sizeof(float);
    }
    c.vertexBuffers=points;c.vertexStrideInBytes=sizeof(float4);
    c.widthBuffers=radii;c.widthStrideInBytes=sizeof(float4);
    c.indexBuffer=f.starts.d;c.indexStrideInBytes=sizeof(U);
    c.flag=OPTIX_GEOMETRY_FLAG_DISABLE_ANYHIT;
    c.endcapFlags=OPTIX_CURVE_ENDCAP_DEFAULT;
    f.gas.build(in,false,false,keys,perf23::CURVE_GAS);
}
extern "C" void curveLayer23(int key,int degree,int nv,int ns,const float4 *v,const float *arc,const U *starts,const uchar4 *pigment){
    buildFibre23(key,degree,1,nv,ns,v,arc,starts,pigment);
}
extern "C" void movingCurve23(int key,int nv,int ns,const float4 *v,const float *arc,const U *starts,const uchar4 *pigment){
    buildFibre23(key,3,3,nv,ns,v,arc,starts,pigment);
}
