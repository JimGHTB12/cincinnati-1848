#pragma once
#include <atomic>
#include <thread>
#include <cstdlib>
#include "mesh.hpp"
// Independent island solves. Each one sees the same absolute time, contact
// raster and baked linen. Keep group order in the final stream even if the
// more complex islands finish later. The single bind-pose pass remains
// serial to preserve chart offsets and avoid per-lane UV allocations.
namespace batch {
constexpr int count=8;
inline int parallelism(){
 if(const char* env=getenv("LIVING_CITY_THREADS"))return clamp(atoi(env),1,count);
 return clamp(int(thread::hardware_concurrency())/3,1,6);
}
inline void evaluate(Mesh&result,double t,const double*data,int threads){
 array<Mesh,count> parts;
 constexpr int order[]={2,0,4,7,3,1,5,6};
 constexpr size_t verts[]={680000,345000,568000,270000,252000,53000,18000,160000};
 constexpr size_t faces[]={810000,438000,785000,456000,443000,100000,24000,252000};
 atomic_int queue{0};
 auto map=support::grid,street=support::street;
 auto task=[&](){
  support::grid=map;support::street=street;
  for(;;){
   int i=queue.fetch_add(1,memory_order_relaxed);
   if(i>=count)break;
   int j=order[i];auto &m=parts[j];
   m.verts.reserve(verts[j]);m.faces.reserve(faces[j]);
   m.kinds.reserve(faces[j]);m.colors.reserve(faces[j]);
   live(m,t,data,j+1);
   for(auto& k:m.kinds)if(k==10)k=22;
   m.finish();
  }
 };
 vector<thread> pool;
 for(int i=1;i<threads;i++)pool.emplace_back(task);
 task();
 for(auto &worker:pool)worker.join();
 size_t n=0,f=0;
 for(auto &part:parts){n+=part.verts.size();f+=part.faces.size();}
 result.verts.reserve(n);result.normals.reserve(n);
 result.faces.reserve(f);result.colors.reserve(f);result.kinds.reserve(f);
 for(auto &part:parts){
  int offset=result.verts.size();
  auto add=[](auto&into,const auto&arr){into.insert(into.end(),arr.begin(),arr.end());};
  add(result.verts,part.verts);add(result.normals,part.normals);
  if(offset)for(Face &a:part.faces){a.a+=offset;a.b+=offset;a.c+=offset;}
  add(result.faces,part.faces);add(result.colors,part.colors);add(result.kinds,part.kinds);
 }
}
}
