#pragma once
#include "skiff.hpp"
namespace wm26 {
// Curtain-following sample volume. Axes are time, hull arc parameter,
// and transverse offset in water. Values are height metres, never imagery.
struct Cache {
    enum {Hz=120,F=97,U=65,V=25,N=F*3*U*V};
    static constexpr float step=.0125f;
    std::vector<float> values;
    Cache():values(N){}
    void load(const std::string& path){
        std::ifstream f(path,std::ios::binary);
        if(!f.read((char*)values.data(),N*sizeof(float)))throw std::runtime_error("Missing slap height cache");
    }
    float sample(int part,double t,float u,float offset)const{
        float frame=std::clamp(float((t-17.)*Hz),0.f,float(F-1));
        float a=clip(u)*(U-1),b=std::clamp(offset/step,0.f,float(V-1));
        int i=std::min(int(frame),F-2),j=std::min(int(a),U-2),k=std::min(int(b),V-2);
        auto slice=[&](int f){
            const float* p=values.data()+((f*3+part)*U+j)*V+k;
            return lerp1(lerp1(p[0],p[1],b-k),lerp1(p[V],p[V+1],b-k),a-j);
        };
        return lerp1(slice(i),slice(i+1),frame-i);
    }
};
}
