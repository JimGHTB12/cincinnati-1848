#pragma once
// After the director's own cast_host.inl. Do not include a second copy of
// #26's Splash when building a frozen director. World Y-up until layer().
#define SC40_EXISTING_WM26
#include "contact.hpp"
#undef SC40_EXISTING_WM26
namespace sc40 {
#include "sole54.inl"
// The shutter caller owns the optional yawl rig. Null keeps the offscreen
// bow out of the passenger shot and requires no extra files for the ford.
inline void upload(double time,Curtain* bow=nullptr,State* record=nullptr){
    State empty{};
    State& s=record?*record:empty;
    s.count=0;
    if(!bow&&(time<40.24||time>56.94||(time>47.3&&time<55.017))){
        wm26::uploadCast(time);
        return;
    }
    wm26::SprayMesh m;
    if(bow)bow->frame(time,m,s);
    shed54(time,m);
    contactsAt(time,m,s);
    wm26::cast(time,m);
    // Preserve the sole -26 instance including empty samples, to clear
    // all geometry from earlier strata without adding a second path.
    std::vector<::V> pos(m.p.begin(),m.p.end()),normals;
    normals.reserve(3*m.tri.size());
    for(auto t:m.tri){
        normals.emplace_back(m.n[t.x]);
        normals.emplace_back(m.n[t.y]);
        normals.emplace_back(m.n[t.z]);
    }
    ::layer(wm26::sprayLayer,int(pos.size()),int(m.tri.size()),pos.data(),
            m.tri.data(),m.mat.data(),normals.data(),nullptr,1);
}
}
