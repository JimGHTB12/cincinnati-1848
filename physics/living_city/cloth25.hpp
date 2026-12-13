#pragma once
// Optional C++ geometry experiment on a single full length sleeve. All
// lengths are metres. The shoulder, hand, pose and bind labels are inputs.
// Sweeps straight panels into the envelope of two overlapping cylinders.
// Only the overlying textile changes. No frame history, no texture fetch.
#include <cmath>
#include <cstddef>
#include <algorithm>
namespace md25 {
namespace cut {
struct P {
    double x,y,z;
    P operator+(P b)const{return {x+b.x,y+b.y,z+b.z};}
    P operator-(P b)const{return {x-b.x,y-b.y,z-b.z};}
    P operator*(double s)const{return {x*s,y*s,z*s};}
    double dot(P b)const{return x*b.x+y*b.y+z*b.z;}
    P cross(P b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    double norm()const{return std::sqrt(dot(*this));}
    P unit()const{return *this*(1./std::max(1.e-12,norm()));}
};
inline double sq(double x){return x*x;}
inline double ramp(double x){x=std::clamp(x,0.,1.);return x*x*(3.-2.*x);}
inline double lobe(double x){return std::exp(-x*x);}
inline double smoothmax(double a,double b,double w){return .5*(a+b+std::sqrt(sq(a-b)+w*w));}
struct Ease {
    // This angle is the brushing worker's k22 meridian measured in
    // its frame-zero anatomical flexion plane, in radians.
    double flatten=.45,roll=.004,gather=.0024,bindPhase=-2.69;
};
struct Roll {
    P start,elbow,stop,upper,lower,axis,inner,back;
    double bend,la,lb,tanHalf,radius,compression;
    Roll(P shoulder,P joint,P cuff,double r):start(shoulder),elbow(joint),stop(cuff),radius(r){
        la=(elbow-start).norm();
        lb=(stop-elbow).norm();
        upper=(elbow-start).unit();
        lower=(stop-elbow).unit();
        P turn=upper.cross(lower);
        bend=std::atan2(turn.norm(),upper.dot(lower));
        axis=turn.unit();inner=axis.cross(upper);back=axis.cross(lower);
        tanHalf=std::tan(.5*bend);
        compression=std::clamp((bend-1.08)/1.45,0.,1.);
    }
    // Normal section of the bicep. Transport its angle through the joint
    // without choosing a new world "up" on the forearm. Treat the outer
    // bend as a wrap, and the pinched inside as an eased, shortened panel.
    P drape(double v,P d,double size,double phase,const Ease& controls)const{
        double a=d.dot(inner),b=d.dot(axis);
        if(bend<1.e-5)return start+(stop-start)*v+d*size;
        // Flatten the compressed inside of both tubes just where they
        // meet. The shoulder and hand cross-sections remain unchanged.
        double innerLoad=ramp((a+.24)/1.16)*compression;
        double rho=radius*(1.-controls.flatten*innerLoad);
        double shoulder=rho*a;
        double innerRoll=controls.roll;
        double center=smoothmax(0.,shoulder+innerRoll,.010);
        double trim=std::min(.94*std::min(la,lb),center*tanHalf);
        center=trim/tanHalf;
        double arcR=std::max(.0015,center-shoulder);
        double runA=la-trim,runB=lb-trim;
        double arc=arcR*bend,total=runA+arc+runB;
        double s=std::clamp(v,0.,1.)*total;
        double theta=std::clamp((s-runA)/arc,0.,1.)*bend;
        P m=inner*std::cos(theta)-upper*std::sin(theta);
        P restarm=inner*a+axis*b;
        P resthand=back*a+axis*b;
        P p=s<runA ? start+upper*s+restarm*rho :
            (s>=runA+arc ? stop+lower*(s-total)+resthand*rho :
            elbow-upper*trim+inner*center+axis*(rho*b)-m*arcR);
        // Reduce the stored bend ridges on the stretched outside. Fold
        // amplitude rises toward compressive load and falls at both ends.
        double atElbow=lobe((s-runA-arc*.5)/(.069+.38*arc));
        double fit=atElbow*ramp(v/.16)*ramp((1.-v)/.16);
        double r=size+(rho-size)*fit*(.47+.49*innerLoad);
        double gather=controls.gather*(.18+innerLoad)*fit;
        double t=(s-runA-arc*.5)/.016+.84*std::sin(phase+.61)+.32*b;
        double wrinkle=gather*(lobe((t+1.33)/.72)-.67*lobe((t+.47)/.54)
                         +.81*lobe((t-1.64)/.57)-.48*lobe((t-2.52)/.65));
        double extra=(r-rho)+wrinkle;
        // Do not let thickening completely consume the inner radius.
        if(a>0){
            double limit=.55*arcR/std::max(.1,a);
            double near=std::max(0.,std::max(runA-s,s-runA-arc));
            extra=std::min(extra,limit+.65*near);
        }
        return p+(m*a+axis*b)*extra;
    }
};
// One 28 x 45 sleeve from the current actor generator. Duplicate the
// seam explicitly so identical geometry carries two signed UV values.
template<int W=29,int H=46>
inline bool cloth(const P* source,P* deformed,Ease options={}){
    static_assert(H==46 && W==29,"This adapter fits a full-length 28 by 45 sleeve");
    P center[H]={};
    for(int j=0;j<H;++j)for(int i=0;i<W-1;++i)
        center[j]=center[j]+source[j*W+i]*(1./(W-1));
    constexpr int anchor=7;
    P start=center[anchor],stop=center[H-1];
    P U=(center[19]-start).unit(),V=(center[44]-center[34]).unit();
    double d=U.dot(V);
    if(std::abs(d)>.95)return false;
    P span=stop-start;
    double la=(span.dot(U)-span.dot(V)*d)/(1.-d*d);
    double lb=(span.dot(V)-span.dot(U)*d)/(1.-d*d);
    if(std::min(la,lb)<.14 || std::max(la,lb)>.39)return false;
    P elbow=(start+U*la+stop-V*lb)*.5;
    double avg=0;
    for(int j=13;j<=35;++j)for(int i=0;i<W-1;++i)
        avg+=(source[j*W+i]-center[j]).norm();
    double radius=.915*avg/(23*(W-1));
    Roll bend(start,elbow,stop,radius);
    // Material zero is fixed in the anatomical flexion plane. A world
    // up-vector can become parallel to either bone mid-stroke. Preserve
    // the phase through this event, including the leading shoulder cap.
    for(int j=0;j<H;++j){
        P centroid{};
        // The source closes its end caps with a fan from vertex zero.
        // A concave, corrugated end ring crosses that fan. Fit a planar
        // ellipse of equal mean radius within the final two ring spans.
        double blendEnd=ramp(1.-std::min(j,H-1-j)/2.4);
        double averageRadius=0.;
        if(blendEnd>0.)for(int a=0;a<W-1;++a)
            averageRadius+=(source[j*W+a]-center[j]).norm()/(W-1);

        for(int i=0;i<W-1;++i){
            int index=j*W+i;
            double turn=6.283185307179586*i/(W-1);
            double theta=options.bindPhase-turn;
            P radial=bend.inner*std::cos(theta)+bend.axis*std::sin(theta);
            P original=source[index]-center[j];
            double r=original.norm();
            if(j<=anchor){
                double axial=original.dot(U);
                double distance=std::sqrt(std::max(0.,sq(r)-sq(axial)));
                deformed[index]=center[j]+radial*distance+U*axial;
            }else{
                double v=double(j-anchor)/(H-1-anchor);
                deformed[index]=bend.drape(v,radial,r,turn,options);
            }
            if(blendEnd>0.){
                P along=(j<=anchor?bend.inner:bend.back);
                P edge=center[j]+along*(1.025*averageRadius*std::cos(theta))
                         +bend.axis*(.975*averageRadius*std::sin(theta));
                deformed[index]=deformed[index]*(1.-blendEnd)+edge*blendEnd;
            }
            centroid=centroid+deformed[index]*(1./(W-1));
        }
        if(j<=anchor || j==H-1)
            for(int i=0;i<W-1;++i)deformed[j*W+i]=deformed[j*W+i]+(center[j]-centroid);
        deformed[j*W+W-1]=deformed[j*W];
    }
    return true;
}

// Call immediately after the full-length armCloth surface, before cuff
// loft or any further points. Writes existing point positions in place.
// Use on both the rest pass and time samples. No mesh allocation or state.
template<class Points>
inline bool fitSleeve(Points& points,std::size_t first){
    constexpr std::size_t n=46*29;
    if(first>points.size()||points.size()-first!=n)return false;
    P a[n],b[n];
    for(std::size_t i=0;i<n;++i){
        const auto& v=points[first+i];
        a[i]={double(v.x),double(v.y),double(v.z)};
    }
    if(!cloth(a,b))return false;
    for(std::size_t i=0;i<n;++i){
        auto& v=points[first+i];
        v.x=static_cast<decltype(v.x)>(b[i].x);
        v.y=static_cast<decltype(v.y)>(b[i].y);
        v.z=static_cast<decltype(v.z)>(b[i].z);
    }
    return true;
}
}
}
