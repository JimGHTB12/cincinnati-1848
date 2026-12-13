#include "../living_city/mesh.hpp"
#include "digit31.hpp"
#include "../photoreal_humans/plate49.hpp"
#include "../photoreal_humans/grip_curves.hpp"
#include <memory>
#include <string>
#include "dermis.hpp"
namespace {
struct Hand28 {
 Mesh m;
 vector<float> uv;
 struct Fibres{
  vector<Point> points;
  vector<float> radii;
  vector<int> starts;
  vector<RGB> colors;
  vector<uint8_t> kinds;
 } hair;
};
thread_local string problem;
constexpr int depth=3;
}
extern "C" const char* grip_problem28(){return problem.c_str();}
extern "C" Hand28* brush28(double t,size_t* n,void** ptr){
 try{
  problem.clear();
  auto run=make_unique<Hand28>();
  auto& m=run->m;
  auto& f=run->hair;
  restPass=true;
  vector<Point> precise;
  hm31::rooftop(m,t,&precise,depth);
  m.finish();
  if(precise.size()!=hm31::mesh(depth).rest.size()||precise.size()>m.normals.size())
   throw runtime_error("Unexpected hand normal count");
  copy(precise.begin(),precise.end(),m.normals.begin());
  human49::appendGrip(m,hm31::mesh(depth).rest,f);
  run->uv.resize(2*m.verts.size());
  m.unwrap(run->uv.data());
  n[0]=m.verts.size();n[1]=m.faces.size();n[2]=f.points.size();n[3]=f.starts.size();
  ptr[0]=m.verts.data();ptr[1]=m.faces.data();ptr[2]=m.colors.data();
  ptr[3]=m.kinds.data();ptr[4]=m.normals.data();ptr[5]=run->uv.data();
  ptr[6]=f.points.data();ptr[7]=f.radii.data();ptr[8]=f.starts.data();
  ptr[9]=f.colors.data();ptr[10]=f.kinds.data();
  return run.release();
 }catch(const std::exception& e){problem=e.what();return nullptr;}
}
extern "C" void release28(Hand28* p){delete p;}
extern "C" void chart28(int n,const Point* p,int nf,const Face* f,const uint8_t* k,float* uv){
 life28::dermis(n,p,nf,f,k,uv);
}
