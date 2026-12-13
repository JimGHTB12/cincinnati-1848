#pragma once
// C++ adapter to module's public mesh ABI. Only the landau (1) and
// steamboat crew (4) groups are requested. Neither needs laundry or wagon data.
#include "mesh.hpp"
#include <fstream>
#include <dlfcn.h>
struct Actors {
    void* lib=nullptr;
    void* (*build)(double,const double*,int,size_t*,void**);
    void (*release)(void*);
    void (*set_bind)(bool);
    void (*rest_uv)(void*,float*);
    vector<signed char> bed;
    vector<float2> rest;
    int group;
    template<class T>T sym(const char* name){
        auto p=dlsym(lib,name);require(p,string("missing ABI ")+name);
        return reinterpret_cast<T>(p);
    }
    explicit Actors(int which):group(which){
        const char* file=getenv("CITY26");
        require(file&&(group==1||group==4),"CITY26 must specify the city library");
        lib=dlopen(file,RTLD_LOCAL|RTLD_NOW);
        if(!lib)throw std::runtime_error(dlerror());
        build=sym<decltype(build)>("build");release=sym<decltype(release)>("release");
        set_bind=sym<decltype(set_bind)>("set_bind");rest_uv=sym<decltype(rest_uv)>("rest_uv");
        std::ifstream src("../terrain_levee/data/contact.npy",std::ios::binary);
        char header[128];require(bool(src.read(header,128))&&string(header+10,118).find("(8641, 11649)")!=string::npos,"DEM");
        bed.resize(8641*11649);
        require(bool(src.read((char*)bed.data(),bed.size())),"contact map");
        sym<void(*)(const signed char*)>("contact_map")(bed.data());
        evaluate(0,true);
    }
    Actors(const Actors&)=delete;
    ~Actors(){if(lib)dlclose(lib);}
    static double travel(double t){
        auto advance=[](double u,double end){
            double q=std::clamp(end-u,0.,1.5);
            return end-.75-q*q/3+std::min(0.,u-end+1.5);
        };
        double q=advance(t,4)-advance(11.5-t,1.5)+.75;
        return 1.22*q+.047*sin(2.1*q)+.12*sin(.77*q);
    }
    Mesh26 evaluate(double t,bool bind=false){
        double data[7]={0,0,0,0,0,travel(t),travel(42)};
        size_t counts[2]={};void* v[5]={};
        set_bind(bind);
        void* obj=build(t,data,group,counts,v);require(obj,"actor sampler");
        size_t n=counts[0],nf=counts[1];Mesh26 m;
        if(bind){
            rest.resize(n);rest_uv(obj,(float*)rest.data());
        }else{
            require(n==rest.size(),"rest count");
            m.p.assign((float3*)v[0],(float3*)v[0]+n);
            m.tri.assign((uint3*)v[1],(uint3*)v[1]+nf);
            m.n.assign((float3*)v[4],(float3*)v[4]+n);m.uv=rest;
            for(size_t i=0;i<nf;i++){
                auto c=((uchar3*)v[2])[i];
                m.mat.push_back({c.x,c.y,c.z,((unsigned char*)v[3])[i]});
            }
        }
        release(obj);
        return m;
    }
};
