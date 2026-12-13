#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>
#include <array>
namespace craft {
constexpr double pi=3.141592653589793;
struct V {
    double x,y,z;
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
    V operator*(double f)const{return {x*f,y*f,z*f};}
};
constexpr V X{1,0,0},Y{0,1,0},Z{0,0,1};
inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline double len(V a){return std::sqrt(a.x*a.x+a.y*a.y+a.z*a.z);}
inline V unit(V a){return a*(1/len(a));}
struct Mat {
    uint8_t r,g,b,k;
    Mat operator*(double f)const{
        auto u=[&](double x){return uint8_t(std::clamp(std::round(x*f),1.,255.));};
        return {u(r),u(g),u(b),k};
    }
};
constexpr Mat iron{63,55,47,5},zinc{120,120,114,5},rust{111,66,40,5},oak{117,80,52,3},
    post{94,65,45,36},brick{116,64,46,1},lime{163,148,123,2},coal{41,35,31,17},
    flax{151,127,91,15},paint{194,184,156,4},slate{87,87,84,20};
struct RNG {
    uint32_t state;
    double operator()(double lo=0,double hi=1){
        state^=state<<13; state^=state>>17; state^=state<<5;
        return lo+(hi-lo)*state/4294967296.;
    }
};
struct Mesh {
    std::vector<std::array<float,3>> points;
    std::vector<std::array<int,3>> faces;
    std::vector<Mat> mats;
    V base{},i=X,j=Y,k=Z;
    void frame(V p={},double yaw=0){
        base=p;i={cos(yaw),0,-sin(yaw)};j=Y;k={sin(yaw),0,cos(yaw)};
    }
    int add(V p){
        V q=base+i*p.x+j*p.y+k*p.z;
        points.push_back({float(q.x),float(q.y),float(q.z)});
        return int(points.size())-1;
    }
    void tri(int a,int b,int c,Mat m){faces.push_back({a,b,c});mats.push_back(m);}
    void quad(int a,int b,int c,int d,Mat m){tri(a,b,c,m);tri(a,c,d,m);}
    void panel(V a,V b,V c,V d,Mat m){
        int n=add(a);add(b);add(c);add(d);quad(n,n+1,n+2,n+3,m);
    }
    // Sections advance along cross(U,V). Flat arrises are real shadow casters.
    void link(int a,int b,int count,Mat m){
        for(int l=0;l<count;l++){int t=(l+1)%count;quad(a+l,a+t,b+t,b+l,m);}
    }
    void cap(int a,int n,bool end,Mat m){
        for(int l=1;l<n-1;l++)tri(a,a+l+!end,a+l+end,m);
    }
    void bar(V a,V b,double w,double h,Mat m,double bevel=.004,V up=Y){
        V d=unit(b-a);
        if(len(cross(up,d))<.01)up=Z;
        V u=unit(cross(up,d)),v=cross(d,u);
        double r=std::min({bevel,w*.23,h*.23,len(b-a)*.22}),x=w/2,y=h/2;
        int start=points.size();
        for(int t=0;t<4;t++){
            double inset=t==0||t==3?r*.68:0;
            V o=(t<2?a:b)+d*(t==1?r:t==2?-r:0);
            for(int s=0;s<4;s++){
                int sx=s==0||s==3?1:-1,sy=s<2?1:-1;
                V p=o+u*(x*sx)+v*(y*sy);
                V A=p-u*(sx*inset)-v*(sy*r),B=p-v*(sy*inset)-u*(sx*r);
                add(s%2?B:A);add(s%2?A:B);
            }
            if(t)link(start+8*t-8,start+8*t,8,m);
        }
        cap(start,8,false,m*.89);cap(start+24,8,true,m*.89);
    }
    void rod(V a,V b,double r,Mat m,int n=9,double end=0,bool ends=true){
        V d=unit(b-a),u=unit(cross(fabs(d.y)>.95?Z:Y,d)),v=cross(d,u);
        int start=points.size();
        for(int t=0;t<2;t++)for(int l=0;l<n;l++){
            double f=2*pi*l/n;add((t?b:a)+(u*cos(f)+v*sin(f))*(t&&end?end:r));
        }
        link(start,start+n,n,m);
        if(ends){cap(start,n,false,m);cap(start+n,n,true,m);}
    }
    void hoop(V center,V axis,double radius,double wire,Mat m,int n=24,int sides=6){
        V d=unit(axis),u=unit(cross(fabs(d.y)>.95?Z:Y,d)),v=cross(d,u);
        int start=points.size();
        for(int l=0;l<n;l++){
            double f=2*pi*l/n; V ray=u*cos(f)+v*sin(f);
            for(int s=0;s<sides;s++){
                double g=2*pi*s/sides;add(center+ray*(radius+wire*cos(g))-d*(wire*sin(g)));
            }
        }
        for(int l=0;l<n;l++)link(start+l*sides,start+(l+1)%n*sides,sides,m);
    }
    void save(const char* file){
        FILE* f=fopen(file,"wb");if(!f)throw std::runtime_error("open mesh");
        auto write=[&](const auto& v){
            uint32_t n=v.size();
            if(!n||fwrite(&n,4,1,f)!=1||fwrite(v.data(),sizeof(v[0]),n,f)!=n)throw std::runtime_error("write mesh");
        };
        write(points);write(faces);write(mats);
        if(fclose(f))throw std::runtime_error("close mesh");
    }
};
}
