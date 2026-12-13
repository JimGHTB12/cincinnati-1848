#pragma once
// Include after people.hpp, in the same translation unit as actor_sockets.
// rows is the unrepacked double[42][36][3] returned by actor_sockets.
// A zero ID omits that entire actor. Use the same mask for every shutter key.
extern "C" int curves28(double t,const V* rows,int* count,void** out){
 static_assert(sizeof(V)==24&&sizeof(Point)==12&&sizeof(RGB)==3&&sizeof(int)==4);
 if(!rows||!count||!out||!std::isfinite(t))return -1;
 static thread_local rig28::Stream s;
 s.points.clear();s.radii.clear();s.starts.clear();s.colors.clear();s.kinds.clear();
 try{
  for(int id=1;id<42;id++)if(rig28::selected(id)){
   auto r=rows+id*36;
   if(!r[13].x)continue;
   if(r[13].x!=id||r[13].y<0||r[13].y>4||!(r[13].z>0))return -2;
   rig28::hair(rig28::basis(r),rig28::basis(r+4),id,int(r[13].y),t,s);
  }
 }catch(const std::exception&){return -3;}
 count[0]=int(s.points.size());count[1]=int(s.starts.size());
 out[0]=s.points.data();out[1]=s.radii.data();out[2]=s.starts.data();
 out[3]=s.colors.data();out[4]=s.kinds.data();
 return 0;
}
