#pragma once
#include "micro.cuh"
#include <fstream>
#include <sstream>
#include <algorithm>
#include <vector>
#include <string>
#include <array>
#include <stdexcept>
namespace wm26 {
using Row=std::array<double,18>;
inline std::vector<Row> readTable(std::string file,int n,int shotIndex){
 std::ifstream csv(file);std::vector<Row> rows;
 std::string line;getline(csv,line);
 while(getline(csv,line)){
 std::replace(line.begin(),line.end(),',',' ');
 std::istringstream stream(line);Row r{};
 for(int j=0;j<n;++j)if(!(stream>>r[j]))throw std::runtime_error("CSV "+file);
 if(int(r[shotIndex])==4)rows.push_back(r);
 }
 if(rows.empty())throw std::runtime_error("No shot 4 rows in "+file);
 return rows;
}
inline float3 add3(float3 a,float3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline float3 sub3(float3 a,float3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline float dot3s(float3 a,float3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float3 cross3s(float3 a,float3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
struct Pose {
 float3 c,b,p,u;
 float3 rotate(float3 x)const{return add3(add3(scaled(b,x.x),scaled(p,x.y)),scaled(u,x.z));}
 float3 world(float3 x)const{return add3(c,rotate(x));}
 std::array<float,12> matrix()const{return {b.x,p.x,u.x,c.x,b.y,p.y,u.y,c.y,b.z,p.z,u.z,c.z};}
};
struct Track {
 std::vector<Row> hull,probe,cam;
 explicit Track(const std::string& dir):hull(readTable(dir+"/evidence/hull.csv",18,0)),
 probe(readTable(dir+"/probe_levels.csv",7,0)),cam(readTable(dir+"/evidence/boat.csv",12,11)){
 if(hull.size()!=145||cam.size()!=144||probe.size()<193||fabs(probe[48][1]-17)>1e-5)
 throw std::runtime_error("Incorrect prewake probe/pose range");
 }
 Pose pose(double t)const{
 double f=std::clamp((t-17.)*24.,0.,144.);
 int i=std::min(143,int(f));
 auto col=[&](int j){return float(hull[i][j]+(f-i)*(hull[i+1][j]-hull[i][j]));};
 return {{col(2),col(3),col(4)},{col(5),col(6),col(7)},{col(8),col(9),col(10)},{col(11),col(12),col(13)}};
 }
 float level(double t,bool port)const{
 double f=std::clamp((t-17.)*24.,0.,144.);
 int i=std::min(143,int(f)),j=port?5:3;
 return lerp1(probe[48+i][j],probe[49+i][j],f-i);
 }
 float relative(double t,bool port)const{
 Pose s=pose(t);
 return level(t,port)-s.c.y-(port?.61f*s.p.y:1.75f*s.b.y);
 }
 float approach(double t,bool port)const{
 return 12.f*(relative(t+1./24,port)-relative(t-1./24,port));
 }
};
// Exact unretimed sample centres f409 and f413, source audio.
struct Impact {int frame,sign;bool port;float scale;};
constexpr Impact contacts[]={{409,-1,false,1.f},{409,1,false,.83f},{413,1,true,.62f}};
// Intersection of the director's yawl.h curve with the local crest, with
// 21 mm lap projection and the same longitudinal stem rake.
inline float3 origin(const Track& track,Impact e,double t,float u){
 auto pose=track.pose(t);
 float a=e.port?.43f-.39f*u:2.58f-.401f*u;
 float q=a/2.71f,q2=q*q,q4=q2*q2;
 float elevation=track.level(t,e.port)-pose.c.y-a*pose.b.y;
 float h=clip((elevation+.25f-.078f*q2-.21f*q4)/.744f);
 float x=a-.18f*(1-h)*q4*q;
 float w=(.881f-.85f*powf(q,2.2f))*(.55f+.45f*sqrtf(h))+.020f;
 float3 p=pose.world({x,e.sign*w,elevation});
 p.y=track.level(t,e.port);
 return p;
}
} // wm26
