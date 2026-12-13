// OptiX vertex-motion inputs use world metres and equations of motion
// evaluated at shutter knots. The channel data remains in rest space.
extern "C" void movingLayer(int id,int nkeys,int nv,int nt,V* vertices,uint3* faces,uchar4* colors,V* normals,float2* uv){
 if(nkeys<2||nkeys>16||!nt)abort();
 auto &e=layers[id];
 e.active=true;e.triangles23=nt;e.changing23=true;
 auto &g=e.bvh;
 g.verts.put(vertices,sizeof(V)*nv*nkeys);
 e.indices.put(faces,sizeof(uint3)*nt);
 e.colors.put(colors,nt*4);
 g.geo.reserve(nt*sizeof(Tri));
 if(uv)e.uv.put(uv,sizeof(float2)*nv);
 if(normals)e.normal.put(normals,sizeof(V)*nv*nkeys);
 e.hasNormals=false;
 e.motion={(V*)g.verts.d,normals?(V*)e.normal.d:nullptr,(uint3*)e.indices.d,nv,nkeys};
 materialize<<<(nt+255)/256,256>>>((Tri*)g.geo.d,(V*)g.verts.d,(uint3*)e.indices.d,(uchar4*)e.colors.d,uv?(float2*)e.uv.d:nullptr,nt);
 CUdeviceptr buffers[16];
 for(int i=0;i<nkeys;i++)buffers[i]=g.verts.d+size_t(i)*nv*sizeof(V);
 OptixBuildInput in={};in.type=OPTIX_BUILD_INPUT_TYPE_TRIANGLES;
 auto &a=in.triangleArray;
 a.vertexFormat=OPTIX_VERTEX_FORMAT_FLOAT3;a.vertexBuffers=buffers;a.numVertices=nv;a.vertexStrideInBytes=sizeof(V);
 a.indexFormat=OPTIX_INDICES_FORMAT_UNSIGNED_INT3;a.indexBuffer=e.indices.d;a.numIndexTriplets=nt;a.indexStrideInBytes=12;
 unsigned flags=OPTIX_GEOMETRY_FLAG_DISABLE_ANYHIT;a.flags=&flags;a.numSbtRecords=1;
 g.build(in,true,false,nkeys);
 CU(cudaDeviceSynchronize());
}
