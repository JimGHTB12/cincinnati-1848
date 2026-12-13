#pragma once
#include "../optics_renderer/scene.h"
#include <vector>
#include <minizip/unzip.h>
#include <stdexcept>
#include <string>
#include <array>
#include <cstring>
#include <iostream>
#include <cmath>
#include <algorithm>
using std::vector;
using std::string;
using Matrix=std::array<float,12>;
constexpr Matrix identity={1,0,0,0,0,1,0,0,0,0,1,0};
inline void require(bool ok,const string& msg){if(!ok)throw std::runtime_error(msg);}
inline void checkCuda(cudaError_t e){require(!e,cudaGetErrorString(e));}
// Read the shared uncompressed or DEFLATE geometry containers, not image maps.
struct Archive {
    unzFile f;
    explicit Archive(string path):f(unzOpen64(path.c_str())){require(f,"cannot open "+path);}
    ~Archive(){unzClose(f);}
    template<class T> vector<T> read(string name,string type,bool optional=false){
        if(unzLocateFile(f,(name+".npy").c_str(),1)!=UNZ_OK){
            require(optional,"missing "+name);return {};
        }
        unz_file_info64 info{};
        require(!unzGetCurrentFileInfo64(f,&info,nullptr,0,nullptr,0,nullptr,0)&&!unzOpenCurrentFile(f),"ZIP");
        unsigned char h[10];
        require(unzReadCurrentFile(f,h,10)==10&&!memcmp(h,"\x93NUMPY",6)&&h[6]==1,"NPY v1 only");
        int len=h[8]+256*h[9];
        string data(len,' ');
        require(unzReadCurrentFile(f,data.data(),len)==len&&data.find("'"+type+"'")!=string::npos&&
            data.find("False")!=string::npos,"wrong format "+name+" "+data);
        size_t bytes=info.uncompressed_size-len-10;
        require(bytes<2147483648ULL&&bytes%sizeof(T)==0,"buffer length");
        vector<T> result(bytes/sizeof(T));
        require(unzReadCurrentFile(f,result.data(),bytes)==int(bytes)&&unzCloseCurrentFile(f)==0,"CRC");
        return result;
    }
};
struct Mesh26 {
    vector<float3> p,n;
    vector<uint3> tri;
    vector<uchar4> mat;
    vector<float2> uv;
    void load(string file){
        Archive a(file);
        p=a.read<float3>("vertices","<f4");
        n=a.read<float3>("normals","<f4",true);
        tri=a.read<uint3>("faces","<i4");
        auto c=a.read<uchar3>("colors","|u1");
        auto k=a.read<unsigned char>("kinds","|u1");
        require(c.size()==tri.size()&&k.size()==tri.size()&&(n.empty()||n.size()==p.size()),"mesh length");
        for(size_t i=0;i<k.size();++i)mat.push_back({c[i].x,c[i].y,c[i].z,k[i]});
    }
};
struct Scene26 {
    void* engine;
    vector<void*> mem;
    vector<unsigned> ids;
    vector<Matrix> matrices;
    Scene26():engine(cineCreate(getenv("IR26")?getenv("IR26"):"proof.optixir")){require(engine,cineError());}
    ~Scene26(){cineDestroy(engine);for(auto p:mem)cudaFree(p);}
    template<class T> T* upload(const vector<T>& a){
        if(a.empty())return nullptr;
        T* d; size_t len=a.size()*sizeof(T);
        checkCuda(cudaMalloc(&d,len));mem.push_back(d);
        checkCuda(cudaMemcpy(d,a.data(),len,cudaMemcpyHostToDevice));return d;
    }
    int add(const Mesh26& m){
        require(m.tri.size()==m.mat.size()&&!m.tri.empty(),"triangles");
        Geometry g{upload(m.p),upload(m.tri),upload(m.mat),upload(m.n),upload(m.uv)};
        int id=cineMesh(engine,&g,m.p.size(),m.tri.size());
        require(id>=0,cineError());
        ids.push_back(id);matrices.push_back(identity);return id;
    }
    int load(string path){
        Mesh26 m;m.load(path);
        std::cout<<path<<" "<<m.tri.size()<<" tris\n";
        return add(m);
    }
    void build(){int ec=cineBuild(engine,ids.size(),ids.data(),matrices[0].data());require(!ec,cineError());}
};
