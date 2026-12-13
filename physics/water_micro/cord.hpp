#pragma once
// Diagnostic centreline sweep only. The production shot gets rope from module.
#include "mesh.hpp"
#include "skiff.hpp"
struct Cord {
    vector<float3> xyz;
    double start;
    float radius;
    unsigned points=131;
    Cord(){
        Archive source(getenv("CORD26")?getenv("CORD26"):"../living_city/messenger.npz");
        xyz=source.read<float3>("xyz_m","<f4");
        auto times=source.read<double>("time_s","<f8");
        start=times.front();
        radius=.5*source.read<double>("diameter_m","<f8").at(0);
        require(times.size()==5041&&xyz.size()==points*times.size()&&fabs(start-18)<1e-5&&fabs(radius-.013)<1e-5,"rope tape");
    }
    Mesh26 model(double t)const{
        using namespace wm26;
        double a=std::clamp(120*(t-start),0.,5039.999999);
        int frame=int(a);
        auto node=[&](unsigned j){
            int i=frame*points+j;return blend3(xyz[i],xyz[i+points],a-frame);
        };
        Mesh26 m;
        constexpr unsigned seg=14;
        float3 prev{0,1,0};
        for(unsigned j=0;j<points;++j){
            auto tangent=norm(sub3(node(std::min(j+1,points-1)),node(j?j-1:0)));
            if(fabs(dot3s(tangent,prev))>.975f)prev=fabs(tangent.z)>.75f?float3{1,0,0}:float3{0,0,1};
            auto side=norm(cross3s(prev,tangent));
            prev=norm(cross3s(tangent,side));
            for(unsigned k=0;k<seg;++k){
                float phi=tau*k/seg;
                auto n=add3(scaled(prev,cosf(phi)),scaled(side,sinf(phi)));
                m.p.push_back(add3(node(j),scaled(n,radius)));
                m.n.push_back(n);
                if(j>0){
                    unsigned v=(j-1)*seg+k,w=(j-1)*seg+(k+1)%seg;
                    for(auto f:{uint3{v,v+seg,w},uint3{w,v+seg,w+seg}}){
                        m.tri.push_back(f);m.mat.push_back({133,102,68,15});
                    }
                }
            }
        }
        return m;
    }
};
