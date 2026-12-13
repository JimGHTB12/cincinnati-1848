#include <algorithm>
// Cubic Lagrange interpolation at fractional emission time. Adjacent grains
// share the same read cursor so even grazing Lloyd interference stays coherent.
#include <cmath>
#include <cstdint>
extern "C" void readwave(const float* x,int n,const double* cursor,int blocks,int hop,float* out) {
    for(int b=0;b<blocks;b++){
        double p=cursor[b],v=(cursor[b+1]-p)/hop;
        for(int j=0;j<hop;j++,p+=v){
            int i=(int)std::floor(p);
            if(i<1||i>=n-2){*out++=0;continue;}
            double a=p-i;
            *out++=a*(a-1)*((2-a)*x[i-1]+(a+1)*x[i+2])/6
                + (a-1)*(a+1)*(a-2)*x[i]*.5 - a*(a+1)*(a-2)*x[i+1]*.5;
        }
    }
}

// Damped pulsating bubbles. Minnaert frequency with surface tension correction.
// Small chirp approximates neck separation and shape relaxation after pinch-off.
extern "C" void bubbles(float* y,int n,int sr,int count,const double* events){
    for(int j=0;j<count;j++){
        const double* e=events+4*j;
        const double r=e[1],f=sqrt((4.2*98830+3.2*.144/r)/998)/(2*M_PI*r);
        if (f>17500)continue;
        const double k=M_PI*f*(.020+.00043/sqrt(r)+2*M_PI*f*r/1480)*e[3];
        double phase=0, a=e[2],da=exp(-k/sr);
        int end=std::min(n,(int)((e[0]+7/k)*sr));
        for(int i=(int)(e[0]*sr);i<end;i++){
            double t=i/(double)sr-e[0];
            phase+=2*M_PI*f/sr*(1-.083*exp(-2*k*t));
            if(i>=0)y[i]+=a*sin(phase)*(1-exp(-5*k*t));
            a*=da;
        }
    }
}

// Pressure waves in a nonuniform tract with a nasal side branch. At each
// lossless junction the common pressure is twice the admittance-weighted
// mean of the incident waves. The outgoing wave is common minus incident.
// The small distributed losses are separate from this scattering step.
extern "C" void tract(float *output,const float *source,const float *noise,
                      const float *areas,const float *velum,
                      int ns,int n,int step){
    constexpr int M=30, B=15;
    if(n<16 || n>M)return;
    const double nasal[B]={.12,1.35,1.74,2.66,3.23,4.36,4.71,4.42,
                           4.03,3.12,2.53,2.16,1.55,1.24,.87};
    int fork=std::lround(n*.43);
    double f[M]={},b[M]={},g[M]={},h[M]={},a[M]={},delta[M]={};
    double fN[B]={},bN[B]={},gN[B]={},hN[B]={};
    double old=0, lip=0, front=0, previous=0, previousN=0;
    double port=0, dport=0;
    for(int i=0;i<ns;i++){
        if(i%step==0){
            auto k=i/step;
            for(int j=0;j<n;j++){
                a[j]=areas[k*n+j];
                delta[j]=(areas[(k+1)*n+j]-a[j])/step;
            }
            port=velum[k];
            dport=(velum[k+1]-velum[k])/step;
        }
        old=.79*old+.21*b[0];
        g[0]=source[i]+.79*b[0]+.052*old;
        for(int j=0;j<n-1;j++){
            double p=f[j]*a[j]+b[j+1]*a[j+1];
            double total=a[j]+a[j+1];
            if(j==fork){p+=port*bN[0];total+=port;}
            p*=2./total;
            g[j+1]=(p-b[j+1])*.993;
            h[j]=(p-f[j])*.993;
            if(j==fork)gN[0]=.976*(p-bN[0]);
        }
        for(int j=0;j<B-1;j++){
            const double v=j?nasal[j]:port;
            const double p=2*(fN[j]*v+bN[j+1]*nasal[j+1])/(v+nasal[j+1]);
            gN[j+1]=.965*(p-bN[j+1]);
            hN[j]=.965*(p-fN[j]);
        }
        // Turbulent injection immediately behind the upper incisors.
        g[n-3]+=noise[i]; h[n-4]-=.34*noise[i];
        lip=.39*lip+.61*f[n-1];
        front=.64*front+.36*fN[B-1];
        h[n-1]=-.93*lip;
        hN[B-1]=-.88*front;
        // Far-field pressure follows the derivative of volume velocity,
        // weighted by current lip area. Small radiation end corrections.
        double oral=a[n-1]*(f[n-1]-h[n-1]);
        double nose=.62*nasal[B-1]*(fN[B-1]-hN[B-1]);
        output[i]=(oral-previous)+(nose-previousN);
        previous=oral; previousN=nose;
        for(int j=0;j<n;j++){f[j]=g[j];b[j]=h[j];a[j]+=delta[j];}
        for(int j=0;j<B;j++){fN[j]=gN[j];bN[j]=hN[j];}
        port+=dport;
    }
}

// Conservative visibility through an extruded town plan. For each dominant
// skyline edge return the excess of the two-leg path over the direct segment.
// Angles are resolved in world space and both vertical and side escape are
// considered. This is an energy model, not coherent edge-wave interference.
extern "C" void skyline(const double *a, const double *b, int rays,
                        const double *boxes,int count,double *out) {
    for(int i=0;i<rays;i++,a+=3,b+=3){
        const double dx=b[0]-a[0],dy=b[1]-a[1],dz=b[2]-a[2];
        const double len=std::sqrt(dx*dx+dy*dy+dz*dz);
        double greatest=0;
        if(len>1.){
            const double invx=1/(std::abs(dx)<1e-10?1e-10:dx);
            const double invz=1/(std::abs(dz)<1e-10?1e-10:dz);
            const double plan=std::sqrt(dx*dx+dz*dz);
            for(int j=0;j<count;j++){
                const double *p=boxes+6*j;
                if(p[4]<=std::min(a[1],b[1]) || p[1]>=std::max(a[1],b[1]))continue;
                double x0=(p[0]-a[0])*invx, x1=(p[3]-a[0])*invx;
                double z0=(p[2]-a[2])*invz, z1=(p[5]-a[2])*invz;
                if(x0>x1)std::swap(x0,x1);
                if(z0>z1)std::swap(z0,z1);
                double lo=std::max(x0,z0), hi=std::min(x1,z1);
                // Exclude the emitter's and the listener's own cells.
                if(lo<=0 || hi>=1 || lo>=hi)continue;
                double ylow=a[1]+dy*(dy>0?lo:hi);
                double yhigh=a[1]+dy*(dy>0?hi:lo);
                if(ylow>p[4] || yhigh<p[1])continue;
                double along=.5*(lo+hi)*len;
                double cx=.5*(p[0]+p[3])-a[0],cz=.5*(p[2]+p[5])-a[2];
                double side=(.5*(std::abs(dz)*(p[3]-p[0])+std::abs(dx)*(p[5]-p[2]))
                    -std::abs(dz*cx-dx*cz))/std::max(.001,plan);
                double top=(p[4]-ylow)*plan/len;
                double h=std::max(0.,std::min(top,side));
                double detour=std::hypot(along,h)+std::hypot(len-along,h)-len;
                greatest=std::max(greatest,detour);
            }
        }
        out[i]=greatest;
    }
}

// A load moving through an elastic fiber bundle. Every fiber sticks until
// the spring reaches the local static friction limit. A release transfers
// momentum to the frame, then kinetic friction brakes the fiber on the next
// asperity. Drive and load are independent for each contact.
extern "C" void slip(const double *speed,const double *pressure,
    const double *rough,int samples,double sr,double mass,double stiffness,
    double zeta,double *out){
    const double c=2*zeta*std::sqrt(stiffness*mass);
    double slip=0, v=0, pull=0;
    for(int i=0;i<samples;i++){
        const double surface=std::max(.008,pressure[i]*(1+.19*rough[i]));
        const double motion=std::abs(v)/.011;
        const double mu=surface*(.32+.27*std::exp(-motion*motion));
        slip+=speed[i]/sr;
        double force=slip*stiffness;
        const double freeVelocity=v+(force-c*v)/(mass*sr);
        v=std::copysign(std::max(0.,std::abs(freeVelocity)-mu/(mass*sr)),freeVelocity);
        slip-=v/sr;
        const double next=slip*stiffness;
        out[i]+=next-pull;
        pull=next;
    }
}

// Self-excited steam sheet at the lip of a stopped cup. The incident wave
// has made a round trip to a rigid closed end. A lossy, nearly open lip
// returns it with reversed sign. The jet crosses the gap at a finite speed,
// then injects pressure according to the saturation of its lateral motion.
// Delays are in samples. Fractional length changes continuously under flow.
namespace {
constexpr int RING=4096, MASK=RING-1;
inline double delayed(const double *x,int i,double delay) {
    double t=i-std::clamp(delay,1.05,double(RING-3));
    int k=int(std::floor(t)); double f=t-k;
    return (1-f)*x[k&MASK]+f*x[(k+1)&MASK];
}
}
extern "C" void steamcup(float *sound,const float *opening,const float *disturbance,
    const float *flight,const float *crossing,int n,double jetGain,double bias){
    double bore[RING]={},jet[RING]={};
    double low=0,lip=0,prev=0,bulk=0;
    for(int i=0;i<n;i++){
        const double p=opening[i];
        const double noise=disturbance[i];
        double incident=delayed(bore,i,flight[i]);
        // Viscothermal loss, followed by dispersive reflection at the lip.
        low=.425*low+.575*incident;
        lip=.63*lip+.37*low;
        double reflected=-.973*(.71*low+.29*lip);
        jet[i&MASK]=.67*incident+.33*lip;
        double deflection=delayed(jet,i,crossing[i]);
        // Different edge biases weakly break the positive/negative symmetry.
        double x=jetGain*(1+.16*noise)*deflection;
        double transfer=std::tanh(x+bias)-std::tanh(bias);
        double next=reflected-p*(.27*transfer+.026*noise);
        bore[i&MASK]=next;
        // Pressure in the far field follows the oscillating volume velocity.
        const double flow=incident-next;
        bulk=.957*bulk+.043*flow;
        sound[i]=float((flow-bulk)+4.3*(flow-prev));
        prev=flow;
    }
}

// Weakly coupled pressure waves in the long exhaust pipe. The open mouth
// returns a phase-inverted, low-passed wave. A changing valve termination
// alters the next reflection, so individual coughs have no fixed impulse.
extern "C" void uptake(float *out,const float *pressure,const float *valve,
                       const float *flight,int n) {
    double pipe[RING]={};
    double wall=0,edge=0,prev=0;
    for(int i=0;i<n;i++){
        double q=delayed(pipe,i,flight[i]);
        wall=.63*wall+.37*q;
        edge=.72*edge+.28*wall;
        double v=valve[i];
        double next=pressure[i]-(.66-.31*v)*(.66*wall+.34*edge);
        pipe[i&MASK]=next;
        out[i]=float(.7*next+1.3*(next-prev));
        prev=next;
    }
}

// Small deflection of an iron tire segment above the hub trajectory. The
// measured trajectory includes the large heave, so only the relative degree
// of freedom between rim and road is integrated here. A unilateral Hertz
// contact can lose contact and reseat. No tension is transmitted by stone.
// Each member of a front/rear pair sees the same road in material coordinates.
extern "C" void rim_contact(const float *rough, const float *load,
                            const float *mud, int n, double sr, double m,
                            double k, double kh, double damping,
                            float *reaction, float *spoke) {
    double x=0, v=0, last=rough[0];
    const double h=.5/sr;
    const double c=2*damping*std::sqrt(k*m);
    for(int i=0;i<n;i++){
        const double stiff=kh*(1.-.44*mud[i]);
        const double inv=std::cbrt(load[i]/stiff);
        const double depth=inv*inv;
        double f=0;
        for(int j=0;j<2;j++){
            double z=last+(rough[i]-last)*(.5+.5*j);
            double overlap=std::max(0.,depth+z-x);
            double speed=(rough[i]-last)*sr-v;
            double contact=stiff*overlap*std::sqrt(overlap)
                         *std::max(0.,1.+(.8+.92*mud[i])*speed);
            f+=.5*(contact-load[i]);
            double a=(contact-load[i]-k*x-c*v)/m;
            v+=a*h;
            x+=v*h;
        }
        last=rough[i];
        reaction[i]=f;
        spoke[i]=k*x+c*v;
    }
}

// Two weakly coupled, self-excited labia. Quasistatic bronchial pressure
// changes damping, while each side has independent time-varying tension.
// Substepping keeps the fastest, partially locked gestures stable.
extern "C" void syrinx(float *out,const float *p,const float *fl,const float *fr,
                       const float *air,int n,double sr){
    double xl=.018,xr=-.035,vl=.0,vr=.01;
    for(int i=0;i<n;i++){
        const double hl=2*M_PI*fl[i]/(4*sr),hr=2*M_PI*fr[i]/(4*sr);
        double y=0.;
        for(int k=0;k<4;k++){
            double dl=.096*(1.5*p[i]-.38-xl*xl);
            double dr=.09*(1.23*p[i]-.43-xr*xr);
            double al=dl*vl-xl-.037*xl*xl*xl+.019*(xr-xl)+.006*air[i];
            double ar=dr*vr-xr-.055*xr*xr*xr+.027*(xl-xr)+.009*air[i];
            vl+=al*hl; vr+=ar*hr;
            xl+=hl*vl; xr+=hr*vr;
            y+=.25*(vl+.31*vr);
        }
        out[i]=p[i]*(y+.19*air[i]);
    }
}

// A small flow-driven, two-mass approximation of the vocal folds.
// Negative damping from steady air excites motion of the lower edge.
// The upper lip follows one mucosal transit later. Airflow is choked by
// the narrower of the two openings and relaxes through a short inertive
// column. Dimensionless displacements are scaled by the mean open gap.
extern "C" void folds(float *flow, const float *freq,const float *supply,
                      const float *gap,const float *fluct,int n,double fs,
                      double coupling,double inertia){
    double x=.04,v=1.13,y=-.48,w=.39,air=0.;
    const double tau=.5/fs,eps=.005;
    const double rec=1.-std::exp(-tau/inertia);
    for(int i=0;i<n;++i){
        double h=M_PI*freq[i]/fs;
        double q=0.;
        const double g=gap[i],p=std::max(.0f,supply[i]);
        for(int k=0;k<2;++k){
            double av=.234*(.27+.86*p-.91*x*x)*v-x-.0087*x*x*x
                      +.014*(y-x)+.021*fluct[i];
            double aw=coupling*(x-y)-.762*w+.013*fluct[i];
            v+=av*h; x+=v*h;
            w+=aw*h; y+=w*h;
            double a=.48*x+g, b=.327*y+g;
            double narrow=.5*(a+b-std::sqrt((a-b)*(a-b)+eps));
            double open=.5*(narrow+std::hypot(narrow,.056));
            // Gap-dependent orifice discharge. A small turbulent
            // pressure remains near the last moment of closure.
            double target=std::sqrt(p)*open*(1+.017*fluct[i]);
            air+=rec*(target-air);
            q+=.5*air;
        }
        flow[i]=std::isfinite(q)?q:0.;
    }
}

// Radiated pressure from the displacement of an irregular free surface.
// A pocket of volume V grows and contracts at different rates as its
// lip pinches shut. The monopole pressure is proportional to d²V/dt².
// Each packet is synthesized directly from its event time, width, initial
// orientation and recovery ratio. Sub-sample timing avoids discretized hiss.
extern "C" void water_packets(float* y,int n,int sr,int count,const double *events){
    for(int j=0;j<count;++j){
        const double *e=events+4*j;
        const double center=e[0]*sr;
        const double width=e[1]*sr;
        const double height=e[2];
        const double ratio=e[3];
        const int begin=std::max(0,(int)std::floor(center-5.6*width));
        const int end=std::min(n,(int)std::ceil(center+5.6*width*ratio));
        // Recurrence on either side of the peak. Three exponentials
        // per wing replace three per audio sample without a wavetable.
        if(end<=begin)continue;
        double a=0.,b=0.;
        const int middle=(int)std::ceil(center);
        for(int side=0;side<2;side++){
            const int m=side?std::max(middle,begin-1):begin-1;
            const int top=side?end+1:std::min(middle,end+1);
            if(m>=top)continue;
            const double w=side?width*ratio:width;
            const double inv=1./(w*w),step=std::exp(-inv);
            double h=std::exp(-.5*(m-center)*(m-center)*inv);
            double rate=std::exp(-(m-center+.5)*inv);
            for(int i=m;i<top;i++){
                if(i>begin)y[i-1]+=height*width*width*(a+h-2*b);
                a=b; b=h;
                h*=rate;
                rate*=step;
            }
        }
    }
}
