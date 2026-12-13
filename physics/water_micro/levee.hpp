#pragma once
#include "mesh.hpp"
#include "skiff.hpp"
// contract, 120 Hz displacement samples for the flooded rut. The
// independent k32 droplet mesh remains #07's responsibility in production.
inline Mesh26 rut(double time){
 Archive a("../terrain_levee/data/rut_response.npz");
 Mesh26 m;
 m.p=a.read<float3>("vertices","<f4");
 m.tri=a.read<uint3>("faces","<i4");
 auto c=a.read<uchar3>("colors","|u1");
 auto h=a.read<short>("height_um","<i2");
 auto begin=a.read<double>("start","<f8").at(0);
 auto hz=a.read<long long>("hz","<i8").at(0);
 double index=(time-begin)*hz;
 if(index>0&&index<h.size()/m.p.size()-1){
 size_t i=size_t(index);
 for(size_t j=0;j<m.p.size();++j)
 m.p[j].y+=1.e-6f*wm26::lerp1(h[i*m.p.size()+j],h[(i+1)*m.p.size()+j],float(index-i));
 }
 for(auto rgb:c)m.mat.push_back({rgb.x,rgb.y,rgb.z,32});
 m.n.resize(m.p.size());
 for(auto f:m.tri){
 auto n=wm26::cross3s(wm26::sub3(m.p[f.y],m.p[f.x]),wm26::sub3(m.p[f.z],m.p[f.x]));
 for(auto i:{f.x,f.y,f.z})m.n[i]=wm26::add3(m.n[i],n);
 }
 for(auto& n:m.n)n=wm26::norm(n);
 // Independent #07 120 Hz solver events. Reconstruct the same ellipsoids
 // from material-point velocities and the same time-stamped damp marks.
 if(getenv("CITY26")){
 auto drops=a.read<std::array<float,9>>("drops","<f4");
 using namespace wm26;
 for(const auto& e:drops){
 float dt=float(time-e[0]); if(dt<=0||dt>=e[8])continue;
 constexpr float g=9.80665f;
 float3 p{e[1]+dt*e[4],e[2]+dt*(e[5]-.5f*g*dt),e[3]+dt*e[6]};
 float3 v{e[4],e[5]-dt*g,e[6]},axis=norm(v);
 float along=1+.45f*sqrtf(dot3s(v,v)),across=1/sqrtf(along);
 unsigned first=m.p.size();
 for(unsigned j=0;j<14;++j){
 float theta=tau*(j%6)/6;
 float3 u=j<12?float3{.843f*cosf(theta),j<6?-.527f:.527f,-.843f*sinf(theta)}:
 float3{0,j==12?-1.f:1.f,0};
 auto pole=scaled(axis,dot3s(axis,u)),flat=sub3(u,pole);
 m.p.push_back(add3(p,scaled(add3(scaled(flat,across),scaled(pole,along)),e[7])));
 m.n.push_back(norm(add3(scaled(flat,1/across),scaled(pole,1/along))));
 }
 for(unsigned i=0;i<6;i++){
 unsigned j=(i+1)%6;
 for(auto f:{uint3{i,j,6+i},uint3{6+i,j,6+j},uint3{12,j,i},uint3{13,6+i,6+j}}){
 m.tri.push_back({first+f.x,first+f.y,first+f.z});m.mat.push_back({67,54,36,32});
 }
 }
 }
 Archive marks("../terrain_levee/data/prints.npz");
 auto ts=marks.read<float>("wet_at","<f4");
 auto v=marks.read<float3>("vertices","<f4"),normal=marks.read<float3>("normals","<f4");
 auto colors=marks.read<uchar3>("colors","|u1");
 auto count=std::lower_bound(ts.begin(),ts.end(),time)-ts.begin();
 require(v.size()==3*ts.size()&&normal.size()==v.size()&&colors.size()==ts.size(),"print dimensions");
 unsigned first=m.p.size();
 m.p.insert(m.p.end(),v.begin(),v.begin()+3*count);m.n.insert(m.n.end(),normal.begin(),normal.begin()+3*count);
 for(int i=0;i<count;++i){
 unsigned j=first+3*i;
 m.tri.push_back({j,j+1,j+2});m.mat.push_back({colors[i].x,colors[i].y,colors[i].z,31});
 }
 }
 return m;
}
inline void ground26(Scene26& s){
 for(int i=0;i<=4;++i)s.load("../terrain_levee/scene_paving_"+std::to_string(i)+".npz");
 s.load("../terrain_levee/scene_sediment.npz");s.load("../terrain_levee/scene_pools.npz");
 s.load("../terrain_levee/scene_wicking.npz");
}
