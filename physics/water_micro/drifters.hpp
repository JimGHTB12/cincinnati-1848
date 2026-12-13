#pragma once
#include "mesh.hpp"
#include "skiff.hpp"
// Match module's animated track and rest mesh exactly. No second solver.
struct Drifters {
    struct Sample {float x,y,z,a,b,c;};
    vector<Sample> track;
    vector<int> owner;
    vector<float3> local;
    Mesh26 m;
    int count;
    Drifters(){
        const char* path=getenv("DRIFT26_FILE");
        Archive a(path?path:"../river_sim/drift.npz");
        track=a.read<Sample>("track","<f4");owner=a.read<int>("owner","<i4");
        local=a.read<float3>("local","<f4");m.tri=a.read<uint3>("faces","<i4");
        auto c=a.read<uchar3>("colors","|u1");
        auto k=a.read<unsigned char>("kinds","|u1");
        count=track.size()/1441;
        require(count*1441==int(track.size())&&local.size()==owner.size(),"track length");
        for(size_t i=0;i<k.size();++i)m.mat.push_back({c[i].x,c[i].y,c[i].z,k[i]});
        m.p.resize(local.size());
    }
    Mesh26& sample(double t){
        using namespace wm26;
        int i=std::clamp(int(t*24),0,1439);
        float f=clip(t*24-i);
        vector<Pose> frames;
        for(int j=0;j<count;++j){
            auto a=track[i*count+j],b=track[(i+1)*count+j];
            float theta=lerp1(a.a,b.a,f),x=cosf(theta),z=sinf(theta);
            float3 u=norm({x,lerp1(a.b,b.b,f),z}),v=norm({-z,lerp1(a.c,b.c,f),x});
            float3 w=norm(cross3s(v,u));
            frames.push_back({{lerp1(a.x,b.x,f),lerp1(a.y,b.y,f),lerp1(a.z,b.z,f)},u,w,cross3s(u,w)});
        }
        for(size_t j=0;j<local.size();++j)m.p[j]=frames.at(owner[j]).world(local[j]);
        return m;
    }
};
