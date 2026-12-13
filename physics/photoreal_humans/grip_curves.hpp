#pragma once
// Include after living_city/mesh.hpp. Pass the finished pinion Mesh before
// any chart splitting, hm31::mesh(level).rest and a rig28::Stream equivalent.
#include "dorsal.hpp"
namespace human49 {
template<class MeshType,class RestPoints,class Output>
inline void appendGrip(const MeshType& mesh,const RestPoints& rest,Output& out){
 const size_t n=rest.size();
 if(!n||mesh.verts.size()<n||mesh.normals.size()<n||mesh.kinds.size()!=mesh.faces.size())
  throw std::invalid_argument("Incompatible pinion streams");
 Model m;
 auto xyz=[](auto a){return V{float(a.x),float(a.y),float(a.z)};};
 auto offset=xyz(mesh.verts.front());
 m.vertex.reserve(n);
 for(size_t i=0;i<n;i++)
  m.vertex.push_back({(xyz(mesh.verts[i])-offset)*1000,xyz(mesh.normals[i]),xyz(rest[i]),0});
 for(size_t j=0;j<mesh.faces.size();j++){
  if(mesh.kinds[j]!=14)continue;
  auto f=mesh.faces[j];if(unsigned(f.a)>=n||unsigned(f.b)>=n||unsigned(f.c)>=n)continue;
  m.face(f.a,f.b,f.c,Skin);
 }
 dorsal::grow(m);
 int base=int(out.points.size());
 for(size_t k=0;k<m.control.size();k++){
  auto q=m.control[k]*.001f+offset;
  out.points.emplace_back(::V{q.x,q.y,q.z});
  out.radii.push_back(.001f*m.radius[k]);
 }
 for(auto s:m.segment){
  out.starts.push_back(base+int(s.start));out.kinds.push_back(44);
  Rand rng{hash49(s.id)};float c=.68f+.69f*rng();
  out.colors.push_back({uint8_t(97*c),uint8_t(71*c),uint8_t(47*c)});
 }
}
}
