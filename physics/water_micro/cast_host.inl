#pragma once
// Include from director/light/launch.cuh AFTER bridge.cuh is visible.
// Every shutter sample calls uploadCast(s.time) directly before assemble(s).
// id is an external key. The corresponding OptiX instance index is assigned
// later, in addLayers, and must be recorded there for shader-side selection.
#include "cast.hpp"
namespace wm26 {
constexpr int sprayLayer=-26;
struct SprayMesh {
    std::vector<float3> p,n;
    std::vector<uint3> tri;
    std::vector<uchar4> mat;
};
// Optional bow pointer permits a diagnostic insert without making the
// passenger shot depend on external files. The cast needs no runtime cache.
inline void uploadCast(double time,const Splash* bow=nullptr){
    SprayMesh data;
    if(bow)bow->frame(time,data);
    cast(time,data);
    if(data.tri.empty()){
        ::layer(sprayLayer,0,0,nullptr,nullptr,nullptr,nullptr,nullptr,1);
        return;
    }
    // bridge.cuh expects separate normals for all three corners of a face.
    std::vector<::V> p(data.p.begin(),data.p.end()),normals;
    normals.reserve(3*data.tri.size());
    for(auto f:data.tri){
        normals.emplace_back(data.n[f.x]);
        normals.emplace_back(data.n[f.y]);
        normals.emplace_back(data.n[f.z]);
    }
    ::layer(sprayLayer,int(p.size()),int(data.tri.size()),p.data(),data.tri.data(),
            data.mat.data(),normals.data(),nullptr,1);
}
} // wm26
