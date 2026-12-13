#pragma once
#include <cmath>
#include <algorithm>
#include <vector>
#include <cstdint>
#include <fstream>
namespace life {
using std::sin;using std::cos;using std::sqrt;
constexpr double tau=6.283185307179586;
struct P {
    double x,y,z;
    P operator+(P b)const{return {x+b.x,y+b.y,z+b.z};}
    P operator-(P b)const{return {x-b.x,y-b.y,z-b.z};}
    P operator*(double a)const{return {x*a,y*a,z*a};}
    double dot(P b)const{return x*b.x+y*b.y+z*b.z;}
    P cross(P b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    double len()const{return sqrt(dot(*this));}
    P unit()const{return *this*(1./std::max(len(),1.e-15));}
};
struct Color {uint8_t r,g,b,kind;};
struct Point {float x,y,z;};
struct Face {unsigned a,b,c;};
struct Mesh {
    std::vector<Point> v;
    std::vector<Face> f;
    std::vector<Color> c;
    unsigned vertex(P p){v.push_back({float(p.x),float(p.y),float(p.z)});return v.size()-1;}
    void tri(unsigned i,unsigned j,unsigned k,Color rgb){f.push_back({i,j,k});c.push_back(rgb);}
    void quad(unsigned i,unsigned j,unsigned k,unsigned l,Color rgb){tri(i,j,k,rgb);tri(i,k,l,rgb);}
};
// Same north-wind power law and gusts as v7.6 flow.cuh::windAt. Coordinates
// relative to the chosen plume, including the exact GEN WORTH phase.
struct Wind {
    P origin={2.011111,17.05,7.8};
    double seed=22.015625;
    P operator()(P p,double t)const{
        double h=p.y-origin.y,w=origin.x-p.x;
        double along=.85*std::pow(std::max(2.,p.y)*.1,.16)
            +.21*sin(.72*t+.12*w+seed)+.135*sin(1.39*t+.38*h);
        return {-.21*sin(.84*t-.14*h+.5*seed),.065*sin(t*.91+seed+.2*w),along};
    }
};
inline double smooth(double t){t=std::clamp(t,0.,1.);return t*t*(3.-2.*t);}
inline double rand01(unsigned i){
    i^=i>>16;i*=0x7feb352du;i^=i>>15;i*=0x846ca68bu;i^=i>>16;
    return (i+.5)/4294967296.;
}
// Coordinated turns. Heading follows the air-relative tangent. Roll follows
// the centripetal load, and a time-lagged wrist folds during recovery.
inline P track(int i,double t){
    double a=(.39+.017*i)*t+2.43*i;
    return {(i==0?-3.:544.+i*18.)+(22.+i)*cos(a)+2.6*sin(1.9*a),
        7.+i*2.4+2.3*sin(1.83*a)+.51*cos(3.1*a),(i==0?61.:309.+i*10.)+16.*sin(a)+1.22*cos(2.2*a)};
}
inline void swallow(Mesh& m,int i,double t){
    P o=track(i,t),v=(track(i,t+.001)-track(i,t-.001))*500.;
    P acc=(track(i,t+.001)+track(i,t-.001)-o*2.)*1.e6;
    P F=(v-Wind{}(o,t)).unit(),R=F.cross({0,1,0}).unit(),U=R.cross(F);
    double bank=atan2(acc.dot(R),9.81+acc.y);
    R=R*cos(bank)-U*sin(bank); U=R.cross(F);
    auto world=[&](double x,double y,double z){return o+F*x+U*y+R*z;};
    Color mantle{32,44,57,3},belly{197,171,133,3},rust{132,68,41,3},flight{53,49,48,3};
    auto body=[&](double x,double y,double l,double h,double w,Color lo,Color hi){
        int start=m.v.size();
        for(int j=0;j<10;++j){
            double a=3.14159265*((j+.08)/9.16);
            for(int k=0;k<12;++k){
                double b=tau*k/12;
                m.vertex(world(x+l*cos(a),y+h*sin(a)*cos(b),w*sin(a)*sin(b)));
                if(j){
                    int u=start+j*12+k,r=start+j*12+(k+1)%12;
                    m.quad(u-12,r-12,r,u,k>=3&&k<9?lo:hi);
                }
            }
        }
        for(int j:{0,9})for(int k=1;k<11;++k){
            int u=start+12*j;m.tri(u,u+k,u+k+1,hi);
        }
    };
    body(0,0,.061,.016,.018,belly,mantle);
    body(.046,.006,.020,.015,.016,rust,mantle);
    body(.064,.004,.012,.004,.006,flight,flight);
    for(int sign:{-1,1}){
        double phase=tau*(5.45*t+.13*i+.098*sin(t*2.19+i));
        double effort=smooth((sin(2.62*t+i*1.84)+.3)*1.9);
        double beat=.135+.07*cos(t*1.3)+effort*.71*sin(phase);
        P mid=o+R*(sign*.084*cos(beat))+U*(.084*sin(beat));
        double tip=beat-.13+effort*.38*sin(phase-1.46);
        for(int j=0;j<=24;++j){
            double s=j/24.,a=std::min(1.,2*s),b=std::max(0.,2*s-1.);
            P p=o+(mid-o)*a+(R*(sign*cos(tip))+U*sin(tip))*(b*.084);
            double front=.028+.022*sin(3.4*s)-.068*s*s;
            double chord=.003+.068*std::pow(1.-s,.65);
            for(int k=0;k<=4;++k){
                double u=k/4.;
                double twist=.22*effort*cos(phase-1.6*s);
                double y=chord*(.34*u*(1-u)+twist*(.5-u));
                int n=m.vertex(p+F*(front-u*chord)+U*y);
                if(j&&k)m.quad(n-6,n-5,n,n-1,s>.49||u>.6?flight:mantle);
            }
        }
        int root=m.vertex(world(-.031,0,0));
        int feather=m.vertex(world(-.048,0,.009*sign));
        int point=m.vertex(world(-.117,.004,.033*sign));
        int notch=m.vertex(world(-.079,.002,0));
        m.quad(root,feather,point,notch,flight);
    }
}
// Integrate a unit tangent along each warp. Retarded gusts propagate along
// the pennant. The luff is pinned, so its endpoints never drift.
inline P cloth(P socket,double length,double width,double s,double v,double t,int id,bool awning=false){
    P p=socket; int n=int(std::round(s*42.));
    for(int j=0;j<n;++j){
        double q=(j+.5)/42.,tr=t-length*q/1.38;
        P w=Wind{}(socket,tr);
        double gust=w.len(),a=5.15*tr+id*1.91+v*.31;
        double lateral=atan2(w.x,w.z)+q*(.21*sin(a)+.083*sin(2.29*a+v));
        double sag=atan2(.68,1.25*gust*gust)+q*.16*sin(a-.71)+.12*std::exp(-8*q);
        if(awning){lateral=.034*q*sin(a);sag=.16+.064*q*gust*sin(a+2*v);}
        p=p+P{sin(lateral)*cos(sag),-sin(sag),cos(lateral)*cos(sag)}*(length/42);
    }
    return p+(awning?P{width*v,0,0}:P{0,width*v*(1.-.983*s),0});
}
inline void pennants(Mesh& m,double t,const char* file){
    std::ifstream in(file);P p;int style,id=0;
    Color dye[]={{126,39,30,10},{47,58,67,10},{164,116,63,10},{151,46,31,10}};
    while(in>>p.x>>p.y>>p.z>>style){
        for(int j=0;j<=42;++j)for(int k=0;k<=10;++k){
            int n=m.vertex(cloth(p,1.87+.15*sin(id),.562,j/42.,k*.1-.5,t,id));
            if(j&&k)m.quad(n-12,n-1,n,n-11,j<=3||j>=35?Color{206,195,163,10}:dye[style%4]);
        }
        ++id;
    }
}
// Finite-age Lagrangian parcels launched at freight and packet locations.
// Fade by shrinking cross section at birth/death. Stable vertex count.
inline void motes(Mesh& m,double t,int count=1800){
    P centers[]={{58.8,1.32,-6.2},{16.2,8.66,-52.1},{-5.49,18.6,16.32}};
    for(int i=0;i<count;++i){
        unsigned key=i*3019u+173u;
        double span=5.+rand01(key)*4.,tick=t/span+rand01(key+1),age=(tick-floor(tick))*span;
        key+=unsigned(int(floor(tick)))*776401u;
        int type=i%3;
        double r=(type==2?.00011:type==0?.00018:.00052)*(.32+rand01(key+2));
        P p=centers[type]+P{(rand01(key+3)-.5)*1.74,rand01(key+4)*.77,rand01(key+5)-.5};
        auto flow=[&](P x,double u){
            return Wind{}(x,u)+P{.12*sin(2*x.z+u),.19*sin(x.x*2.7+u)-.032-r*88.,.11*cos(x.y+u)};
        };
        for(double a=0;a<age;){
            double dt=std::min(.125,age-a),u=t-age+a;
            p=p+flow(p+flow(p,u)*(.5*dt),u+.5*dt)*dt;a+=dt;
        }
        double a=rand01(key+6)*tau+2.2*t;
        r*=smooth(age/.25)*smooth((span-age)/.4);
        P x=P{cos(a),sin(a),0}*r,y=P{-sin(a)*cos(a*1.3),cos(a)*cos(a*1.3),sin(a*1.3)}*r;
        Color dye=type==2?Color{67,57,50,203}:type?Color{222,214,186,202}:Color{175,141,103,201};
        int n=m.vertex(p+x);m.vertex(p+y);m.vertex(p-x);m.vertex(p-y);m.quad(n,n+1,n+2,n+3,dye);
    }
}
}
