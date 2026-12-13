#pragma once
#include "mesh.hpp"
using namespace craft;
Mesh m;
constexpr Mat linen{200,185,151,22},edge{135,115,82,22},bronze{164,115,57,12},cord{156,129,87,15};
RNG rng{517123};
void line(V a,V b,double sag,double r,Mat c){
    V last=a;
    for(int l=1;l<=16;l++){
        double t=l/16.;V p=a*(1-t)+b*t-Y*(4*sag*t*(1-t));
        m.rod(last,p,r,c,7,0,false);last=p;
    }
}
// Short, partly reefed sun blind. Cloth lives outside the drop-light handles.
// Cords wrap the gathered folds where the sailcloth is under compression.
void blind(double center,double y,double z,double w,double fullness){
    V p{center,y,z};
    m.rod(p-X*(w*.5+.072),p+X*(w*.5+.072),.026,oak,18);
    for(int s:{-1,1}){
        V a=p+X*(w*.5+.038)*s;
        m.rod(a-X*.021,a+X*.021,.039,bronze,16);
        m.bar(a-Z*.225,a,.038,.041,iron);
        m.bar(a-Z*.219-Y*.089,a-Z*.219+Y*.076,.048,.025,iron);
        for(double h:{-.063,.048})m.rod(a-Z*.214+Y*h,a-Z*.196+Y*h,.011,bronze,7);
    }
    auto cloth=[&](double u,double t){
        double x=w*(u-.5);
        double q=exp(-pow((u-.126)/.027,2))+exp(-pow((u-.863)/.027,2));
        double hang=.162+fullness*(.65+.39*sin(pi*u)+.15*sin(u*7.3+.5))-.078*q;
        double phase=7*pi*t+.39*sin(7*u+.6)+.21*sin(19*u+4*t);
        double swell=sin(pi*t);
        double h=t*hang+.018*swell*sin(phase)+.004*sin(47*u+3*t)*t+.012*t*t*sin(4*pi*u);
        double depth=.012+.049*(1-.61*q)*swell*cos(phase)+.017*sin(5*u)*swell+.007*sin(u*27+t*7);
        return p+V{x+.004*swell*sin(phase),-h,depth};
    };
    constexpr int n=108,rows=50;
    for(int j=0;j<=rows;j++)for(int i=0;i<=n;i++){
        double u=i/double(n),t=j/double(rows);
        int a=m.add(cloth(u,t));
        if(i&&j){
            Mat c=(j==rows-2||i==3||i==n-2?edge:linen);
            m.quad(a-n-2,a-1,a,a-n-1,c*(.97+.032*sin(14*u)+rng(-.016,.016)));
        }
    }
    for(int i=0;i<n;i++){
        V a=cloth(i/double(n),1),b=cloth((i+1)/double(n),1);
        m.rod(a,b,.0061,linen*.89,7,0,false);
        if(i%2==0)m.rod(a+Y*.012+Z*.003,b+Y*.012+Z*.003,.0013,edge*.72,5);
    }
    for(double u:{.126,.863}){
        V a=cloth(u,0),b=cloth(u,1)-Y*.008;
        V prev=a-Z*.034;
        for(int i=1;i<=32;i++){
            double phi=2*pi*i/32;
            V q=(a+b)*.5+Y*((a.y-b.y)*.53*cos(phi))-Z*(.047*sin(phi));
            m.rod(prev,q,.0064,cord,7);prev=q;
        }
        m.hoop(b+Y*.013+Z*.031,Z,.014,.0047,cord,14);
    }
}
void belay(){
    V p{-.539,1.74,1.81};
    m.bar(p-Y*.094,p+Y*.094,.058,.067,bronze);
    for(int s:{-1,1}){
        V a=p+Y*(s*.034)+Z*.03;
        m.rod(a,a+Z*.084,.014,bronze,13);
        m.rod(a+Z*.081,a+Z*.081+Y*(s*.075),.013,bronze,13,.008);
        m.rod(p+Y*(s*.069)+Z*.032,p+Y*(s*.069)+Z*.042,.01,iron,6);
    }
    V sheave{-.539,2.616,1.932};
    m.rod(sheave-X*.024,sheave+X*.024,.043,bronze,18);
    m.rod(sheave-X*.032,sheave+X*.032,.014,iron,8);
    m.bar(sheave-Z*.175,sheave,.024,.031,iron);
    line(sheave+Z*.043,p+Z*.094,.012,.0058,cord);
    line(sheave+Y*.041,{-.289,2.627,1.983},.016,.0058,cord);
    V prev=p+Z*.096+Y*.062;
    for(int i=1;i<=96;i++){
        double f=8*pi*i/96;
        V q=p+V{.024*sin(f),.059*cos(f),.095+.0046*f/3.14};
        m.rod(prev,q,.0054,cord,7,0,false);prev=q;
    }
    for(int i=1;i<=156;i++){
        double f=12*pi*i/156;
        V q=p+V{.047*sin(f)+.003*cos(f*2.3),-.095+.149*cos(f)+.006*sin(f*1.2),.126+.011*sin(f*.18)+.004*cos(f*2)};
        m.rod(prev,q,.0052,cord*.96,7,0,false);prev=q;
    }
}
void brackets(){
    // Curved scroll knees support the eaves. Each rail has chamfered ends.
    for(double x:{-1.621,-.54,.54,1.621}){
        V p{x,2.826,1.779};
        m.bar(p-Y*.196,p+Y*.032,.052,.046,paint);
        m.bar(p,p+Z*.218,.051,.042,paint*.96);
        V prev=p-Y*.187;
        for(int i=1;i<=14;i++){
            double t=.5*pi*i/14;
            V q=p+Z*(.193*(1-cos(t)))+Y*(.178*sin(t)-.187);
            m.bar(prev,q,.033,.031,paint*.92,.002);prev=q;
        }
        m.hoop(p+Z*.05-Y*.051,X,.033,.009,paint*.94,18);
        m.rod(p-Y*.164,p-Y*.164+Z*.035,.011,iron,6);
    }
}
