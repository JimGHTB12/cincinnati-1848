#pragma once
#include "mesh.hpp"
#include "splash.hpp"
#include "cast.hpp"
#include "cord.hpp"
#include "actors.hpp"
inline Mesh26 boat(){
    struct Tri {float3 p[3];unsigned color,kind,pad;float2 uv[3];};
    static_assert(sizeof(Tri)==72);
    FILE* f=popen("../river_sim/tmp/skiff_export","r");
    require(f,"skiff_export unavailable");
    Mesh26 m;Tri t;
    while(fread(&t,sizeof(t),1,f)==1){
        unsigned n=m.p.size();
        m.p.insert(m.p.end(),t.p,t.p+3);m.tri.push_back({n,n+1,n+2});
        m.mat.push_back({(unsigned char)(t.color>>16),(unsigned char)(t.color>>8),(unsigned char)t.color,(unsigned char)t.kind});
    }
    require(pclose(f)==0,"skiff_export failed");
    return m;
}
struct BoatShot {
    wm26::Splash splash{"../river_sim","slap.bin"};
    size_t keep=0;unsigned first=0;
    void init(Scene26& scene,Params& p){
        if(getenv("CAMERA26"))splash.track.cam=wm26::readTable(getenv("CAMERA26"),12,11);
        first=scene.add(boat());
        scene.load("../macro_clutter/yawl.npz");
        p.spectral=first;
        p.blue=scene.upload(vector<float>(12));
        keep=scene.mem.size();
    }
    void prepare(Scene26& scene,Params& p,double t,const string& shot){
        require(t>=17&&t<23,"yawl time");
        auto pose=splash.track.pose(t);
        auto M=pose.matrix();
        if(scene.ids.size()>first+2){
            int err=cineTrim(scene.engine,first+2);require(!err,cineError());
            scene.ids.resize(first+2);scene.matrices.resize(first+2);
            while(scene.mem.size()>keep){checkCuda(cudaFree(scene.mem.back()));scene.mem.pop_back();}
        }
        scene.matrices[first]=scene.matrices[first+1]=M;
        checkCuda(cudaMemcpy((void*)p.blue,M.data(),sizeof(M),cudaMemcpyHostToDevice));
        Mesh26 m;
        if(!getenv("NOSPRAY"))splash.frame(t,m);
        if(t>=18){
            if(getenv("CITY26")){
                static Actors crew(4);scene.add(crew.evaluate(t));
            }else{
                static const Cord line;
                scene.add(line.model(t));
            }
            if(!getenv("NOSPRAY"))wm26::cast(t,m);
        }
        p.plate=m.tri.empty()?0:scene.add(m);
        scene.build();
        if(shot=="cast"){
            p.eye={42.009f,.713f,22.235f};p.aim={40.997f,.156f,20.817f};p.hfov=47;
        }else if(shot=="sunbow"){
            p.eye=pose.world({3.333f,1.282f,.415f});p.aim=pose.world({2.202f,.10f,.066f});p.hfov=43;
        }else
        if(shot=="aboard"){
            double frame=std::clamp(24.*t-408.,0.,143.);
            int a=int(frame),b=std::min(143,a+1);
            auto c=splash.track.cam.at(a),q=splash.track.cam.at(b);
            for(int j=1;j<=10;++j){
                if(j==7||j==9)c[j]=(frame-a)<.5?c[j]:q[j];
                else c[j]+=(q[j]-c[j])*(frame-a);
            }
            p.eye={float(c[1]),float(c[2]),float(c[3])};
            p.aim={float(c[4]),float(c[5]),float(c[6])};
            p.hfov=c[7];p.roll=c[10];
        }else if(shot=="bow"){
            p.eye=pose.world({3.182f,-1.53f,.353f});
            p.aim=pose.world({2.21f,0,.073f});p.hfov=43;
        }else if(shot=="spray"){
            p.eye=pose.world({2.721f,-.829f,.181f});
            p.aim=pose.world({2.242f,-.151f,.035f});p.hfov=45;
        }else if(shot=="port"){
            p.eye=pose.world({.885f,1.64f,.192f});
            p.aim=pose.world({.258f,.658f,.061f});p.hfov=38;
        }else if(shot=="lean"){
            p.eye=pose.world({1.58f,-1.128f,1.122f});
            p.aim=pose.world({2.31f,-.277f,.10f});p.hfov=64;
        }
    }
};
