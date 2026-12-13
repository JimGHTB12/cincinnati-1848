#pragma once
#include "life.hpp"
namespace life {
// Vertical load about the sagged reference state. Damped standing waves on
// two spans and a freer valance. Integrate causal wind forcing, so random
// access during a shutter cannot alter a later solution.
struct Canopy {
    double x0,x1,z0,z1;
    double mode[2][3]{};
    Canopy(double left,double right,double back,double front,double t):
        x0(left),x1(right),z0(back),z1(front){
        Wind wind{{80.22823,28.54199,-100.52746},17.34375};
        constexpr double mass=.46,damping=.21,T=12.;
        double span=.5*(x1-x0),depth=z1-z0;
        for(int side=0;side<2;++side)for(int j=0;j<3;++j){
            double w=3.14159265*sqrt(T/mass*(1./(span*span)+(j+1.)*(j+1.)/(depth*depth)));
            double wd=w*sqrt(1.-damping*damping);
            P pos{x0+span*(side+.5),14.9,z0+depth*(.4+.18*j)};
            double u=.85*pow(.1*pos.y,.16);
            for(int k=0;k<192;++k){
                double age=(k+.5)/64.;
                P air=wind(pos,t-age-(pos.z-z0)/u);
                double dp=.61*(.42*(air.z*air.z-u*u)+air.y*air.z+.24*air.x*air.z);
                mode[side][j]+=dp*exp(-damping*w*age)*sin(wd*age)/(64*mass*wd);
            }
        }
    }
    Point apply(Point p)const{
        double u=(p.x-x0)/(x1-x0),v=(p.z-z0)/(z1-z0);
        double s=smooth((v-.039)/.127);
        if(!s)return p;
        int side=u>.505;
        double across=std::clamp((u-(side?.505:.012))/(side?.482:.493),0.,1.);
        double lock=sin(.5*tau*across);
        double q=lock*lock*s;
        const double* a=mode[side];
        double h=q*(a[0]*sin(.5*tau*v)+a[1]*sin(tau*v)+a[2]*sin(1.5*tau*v));
        double hem=q*smooth((v-.85)/.15)*(a[0]+a[1]*sin(52*u)+a[2]*sin(81*u));
        p.y+=float(h+.32*hem);
        p.z+=float(.28*h+hem);
        return p;
    }
};
}
