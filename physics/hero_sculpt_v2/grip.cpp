#include "../living_city/mesh.hpp"
#include "grip.hpp"
struct Arm31 {Mesh mesh;vector<float> uv;};
extern "C" Arm31* brush31(double t,size_t* counts,void** ptr){
 Arm31* a=new Arm31;
 Mesh&m=a->mesh;
 restPass=true;
 sculpt31::rooftop(m,t);
 m.finish();
 a->uv.resize(2*m.verts.size());
 m.unwrap(a->uv.data());
 counts[0]=m.verts.size();counts[1]=m.faces.size();
 ptr[0]=m.verts.data();ptr[1]=m.faces.data();ptr[2]=m.colors.data();
 ptr[3]=m.kinds.data();ptr[4]=m.normals.data();ptr[5]=a->uv.data();
 return a;
}
extern "C" void release31(Arm31* p){delete p;}
