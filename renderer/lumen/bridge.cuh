#pragma once
// Geometry ABI for shared scene packs. World-basis meshes live unchanged in
// GAS object space. Compose the X/Y/Z basis conversion at the instance only.
struct External {
 Accel bvh;
 Buffer indices,colors,normal,uv;bool hasNormals=false;
 MovingMesh motion={};
 Frame placement;
 vector<OptixInstance> placements;
 bool active=false,changing23=false;unsigned long long triangles23=0;
};
map<int,External> layers;
int flightCount=0,flightKinds[3]={};
extern "C" int sprayStats(int *values){
 for(int i=0;i<3;i++)values[i]=flightKinds[i];
 return flightCount;
}
Buffer normalList,motionList,clockSamples,painterNormals45;
__global__ void materialize(Tri *out,const V *v,const uint3 *f,const uchar4 *c,const float2 *uv,int n){
 int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
 uint3 q=f[i];uchar4 m=c[i];
 out[i]={v[q.x],v[q.y],v[q.z],U(m.x)*65536+U(m.y)*256+m.z,m.w,{{},{},{}}};
 if(uv){out[i].uv[0]=uv[q.x];out[i].uv[1]=uv[q.y];out[i].uv[2]=uv[q.z];}
}
extern "C" void layer(int id,int nv,int nt,V*vertices,uint3 *faces,uchar4 *colors,V *normals,float2 *rest,int dynamic){
 if(id==-26){
   flightCount=nt;
   for(int i=0;i<3;i++)flightKinds[i]=0;
   for(int i=0;i<nt;i++){
     int phase=int(colors[i].y)-53;
     if(phase>=0&&phase<=2)flightKinds[phase]++;
   }
 }
 External &e=layers[id];e.motion={};if(!e.placements.empty()){++geometry23::revision;e.placements.clear();}
 if(!nt){e.active=false;return;}
 e.active=true;e.triangles23=nt;e.changing23=dynamic!=0;
 auto &g=e.bvh;
 g.verts.put(vertices,sizeof(V)*nv);e.indices.put(faces,sizeof(uint3)*nt);
 e.colors.put(colors,nt*4);
 g.geo.reserve(nt*sizeof(Tri));
 if(rest)e.uv.put(rest,sizeof(float2)*nv);
 e.hasNormals=normals!=nullptr;
 materialize<<<(nt+255)/256,256>>>((Tri*)g.geo.d,(V*)g.verts.d,(uint3*)e.indices.d,(uchar4*)e.colors.d,rest?(float2*)e.uv.d:nullptr,nt);
 if(normals)e.normal.put(normals,3*nt*sizeof(V));
 OptixBuildInput in={};in.type=OPTIX_BUILD_INPUT_TYPE_TRIANGLES;auto &a=in.triangleArray;
 a.vertexFormat=OPTIX_VERTEX_FORMAT_FLOAT3;a.vertexBuffers=&g.verts.d;a.numVertices=nv;a.vertexStrideInBytes=sizeof(V);
 a.indexFormat=OPTIX_INDICES_FORMAT_UNSIGNED_INT3;a.indexBuffer=e.indices.d;a.numIndexTriplets=nt;a.indexStrideInBytes=12;
 unsigned flags=OPTIX_GEOMETRY_FLAG_DISABLE_ANYHIT;a.flags=&flags;a.numSbtRecords=1;
 // Only external static triangle meshes. Closest hit reads geo and normal.
 const bool pack=!dynamic && std::getenv("CINE_COMPACT_STATIC")!=nullptr;
 g.build(in,dynamic!=0,pack);CU(cudaDeviceSynchronize());
 if(!dynamic && std::getenv("CINE_FREE_STAGING")!=nullptr){
   g.verts.release();e.indices.release();e.colors.release();e.uv.release();
 }
}
#include "motion.cuh"
extern "C" void matrix(int id,const float *a){
 layers[id].placement={{a[3],a[7],a[11]},{a[0],a[4],a[8]},{a[1],a[5],a[9]},{a[2],a[6],a[10]}};
}
// Each placement receives a distinct stable ID. Map through the resident
// placement table to the current template slot when dynamic layers change.
extern "C" int staticPlacements(int id,int count,const float *rows){
 auto it=layers.find(id);
 if(it==layers.end()||!it->second.active||it->second.motion.count>1||!rows||count<1)return -1;
 auto &e=it->second;
 ++geometry23::revision;e.placements.resize(count);
 for(int i=0;i<count;i++){
    const float *m=rows+size_t(i)*12;
    OptixInstance a={};
    // Same basis as Frame{0,X,Z,-Y}. Transform the translation column too.
    for(int j=0;j<4;j++){
       a.transform[j]=m[j];a.transform[j+4]=-m[j+8];a.transform[j+8]=m[j+4];
    }
    a.visibilityMask=255;
    a.traversableHandle=e.bvh.handle;
    e.placements[i]=a;
 }
 return count;
}
void addLayers(vector<OptixInstance>&instances,vector<CUdeviceptr>&triangles,Scene &sc){
 vector<CUdeviceptr> normals(triangles.size(),0);vector<MovingMesh> motion(triangles.size());bool moving=false;
 if(sc.yawlID>=0 && size_t(sc.yawlID)<normals.size())normals[sc.yawlID]=painterNormals45.d;
 sc.sprayID=-1;
 vector<geometry23::Batch> groups;
 for(auto &[idx,e]:layers)if(e.active){
 if(idx==-26)sc.sprayID=triangles.size();
 motion.push_back(e.motion);moving|=e.motion.count>1;
 if(triangles.size()>=placementBase23){fprintf(stderr,"Template table overflow\n");abort();}
 if(!e.placements.empty()){
    groups.push_back({&e.placements,idx,U(triangles.size())});
 }else{
 Frame convert={0,X,Z,-Y};Frame f=convert*e.placement;
 OptixInstance inst={};float a[]={f.u.x,f.v.x,f.w.x,f.p.x,f.u.y,f.v.y,f.w.y,f.p.y,f.u.z,f.v.z,f.w.z,f.p.z};
 memcpy(inst.transform,a,sizeof(a));inst.instanceId=triangles.size();inst.visibilityMask=255;inst.traversableHandle=e.bvh.handle;
 instances.push_back(inst);
 }
 triangles.push_back(e.bvh.geo.d);normals.push_back(e.hasNormals?e.normal.d:0);}
 geometry23::forest.emit(groups,instances,sc);
 const bool movingFibres=geometry23::appendFibres(instances,sc);
 sc.motion=nullptr;sc.clockSlots=nullptr;
 if(moving){
    motionList.put(motion.data(),motion.size()*sizeof(MovingMesh));
    sc.motion=(MovingMesh*)motionList.d;
 }
 if(moving||movingFibres){
    clockSamples.reserve(size_t(sc.w)*sc.h*sizeof(float));
    sc.clockSlots=(float*)clockSamples.d;
 }
 normalList.put(normals.data(),normals.size()*8);sc.normals=(V**)normalList.d;
}
