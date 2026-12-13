#pragma once
// Characteristic solution of two small-scale transport equations. x east,
// z south. Metres, seconds and radians. The state is evaluated at an absolute
// shutter time, so a seek and a continuous run see the same eddies.
namespace airWater {
constexpr int Width=3329, Height=641, gustCount=32, convergenceCount=16;
struct Mode {float kx,kz,frequency,phase,rms;};
struct Forces {Mode air[gustCount],water[convergenceCount];};
inline Forces init(){
    Forces result{};
    // Directionally distributed energy octaves. The archive constrains
    // the gentle north wind. The phases, integral scales, intensity and
    // surface film coverage are inferred, never measured on this date.
    for(int field=0;field<2;field++){
        Mode* target=field?result.water:result.air;
        int n=field?convergenceCount:gustCount;
        double energy=0;
        for(int j=0;j<n;j++){
            unsigned key=18480924u+4013u*j+field*91377u;
            double q=(j+rnd(key))/n;
            double L=field?58*pow(4./58,q):126*pow(3.8/126,q);
            double k=tau/L;
            // Compressed films form narrow, flow-aligned ribbons. Acoustic
            // and image synthesis use the same mean current and wind.
            double theta=field?.5*pi+(rnd(key+2)-.5)*.78:
                            (rnd(key+1)<.64?.5*pi+(rnd(key+2)-.5)*1.52:pi*rnd(key+2));
            double x=k*cos(theta),z=k*sin(theta);
            double turnover=(field?.045:.125)*k*(rnd(key+3)*2.-1.);
            double omega=(field?(-.62*x-.029*z):.612*z)+turnover;
            double a=field?pow(L/23.,-.19):pow(L/20.,1./3.);
            target[j]={float(x),float(z),float(omega),tau*rnd(key+4),float(a)};
            energy+=.5*a*a;
        }
        for(int j=0;j<n;j++)target[j].rms*=float((field?.046:.214)/sqrt(energy));
    }
    return result;
}
HD float response(float cs,float sn,float omegaT){
    // For Df/Dt=(cos(k*x-w*t)-f)/T, the complex transfer function is
    // 1/(1+i*T*(k.u-w)). Use both terms to preserve the group delay.
    return (cs+omegaT*sn)/(1.f+omegaT*omegaT);
}
HD float cgroup(float k){
    const float g=9.80665f,gamma=7.25e-5f;
    return .5f*(g+3.f*gamma*k*k)/sqrtf(k*(g+gamma*k*k));
}
HD float viscousLimit(float k){
    // Inextensible-film limit for amplitude attenuation. Partial coverage
    // interpolates the *loss rate*, never the rendered RGB.
    float w=sqrtf(k*(9.80665f+7.25e-5f*k*k));
    return .5f*k*sqrtf(.5f*1.2e-6f*w);
}
HD float amplitude(float airSpeed,float2 dir,float2 current,float fraction,float T,float k,float residual){
    // Air power varies as |Uair-Uwater|^3. Integrating energy rather than
    // slopes leaves a positive background for incoming gravity waves.
    float relX=dir.x*airSpeed-current.x,relZ=dir.y*airSpeed-current.y;
    float power=(sq(relX)+sq(relZ))/(sq(.62f)+sq(.612f+.029f));
    power*=sqrtf(power);
    float loss=2.f*T*viscousLimit(k);
    float action=(residual+(1.f-residual)*power)*(1.f+loss*.14f)/(1.f+loss*fraction);
    return sqrtf(action);
}
HD float4 solve(const Forces& field,float x,float z,float time,float2 exposure,float2 velocity,float divergence){
    // Keep shallow solver extrema out of the wind driver. The actual
    // pressure-driven jet and reflected packets still carry full momentum.
    float speed=sqrtf(sq(velocity.x)+sq(velocity.y));
    float s=1.f/sqrtf(1.f+sq(sq(speed/1.8f)));
    velocity.x*=s;velocity.y*=s;
    float2 normal=make_float2(sinf(exposure.y),cosf(exposure.y));
    float mean=.612f*exposure.x;
    float ax=mean*normal.x-velocity.x,az=mean*normal.y-velocity.y;
    float inv=1.f/sqrtf(sq(ax)+sq(az)+.0001f);
    ax*=inv;az*=inv;
    float coarse=0,fine=0,skin=0;
    const float T2=5.4f,T3=.97f,T4=.091f;
    const float k2=74.f,k3=317.f,k4=1290.f;
    // Wavenumbers match the optical short-gravity, gravity-capillary and
    // millimetre surface bands. Their envelopes move at group velocity.
    #pragma unroll 1
    for(int i=0;i<gustCount;i++){
        Mode m=field.air[i];
        float w=m.kx*velocity.x+m.kz*velocity.y-m.frequency;
        float a=m.kx*ax+m.kz*az;
        float phi=m.kx*x+m.kz*z+m.phase-m.frequency*time;
        float cs=m.rms*cosf(phi),sn=m.rms*sinf(phi);
        coarse+=response(cs,sn,T2*(w+a*cgroup(k2)));
        fine+=response(cs,sn,T3*(w+a*cgroup(k3)));
        skin+=response(cs,sn,T4*(w+a*cgroup(k4)));
    }
    // D log(C)/Dt = -div(v) + D Laplacian(log(C)) - log(C/C0)/T.
    // The solved flow supplies the slow divergence. Small horizontal
    // convergence modes stand in for unresolved turbulence at the interface.
    float compression=-tanhf(5.f*divergence);
    #pragma unroll 1
    for(int i=0;i<convergenceCount;i++){
        Mode m=field.water[i];
        float w=m.kx*velocity.x+m.kz*velocity.y-m.frequency;
        float T=1.f/(1.f/23.f+.022f*(sq(m.kx)+sq(m.kz)));
        float phi=m.kx*x+m.kz*z+m.phase-m.frequency*time;
        compression-=T*m.rms*response(cosf(phi),sinf(phi),T*w);
    }
    // Finite interfacial sites. Local foam films are modelled independently
    // in wm26 and are never multiplied into this background concentration.
    float film=1.f/(1.f+6.14285714f*expf(-compression));
    float v2=mean+exposure.x*coarse,v3=mean+exposure.x*fine,v4=mean+exposure.x*skin;
    float h=atan2f(az,ax)-.80197f;
    float heading=.5f*atan2f(sinf(2*h),cosf(2*h));
    float concentration=(sq(ax)+sq(az))*exposure.x;
    return make_float4(amplitude(v2,normal,velocity,film,T2,k2,.43f),
                       amplitude(v3,normal,velocity,film,T3,k3,.19f),
                       amplitude(v4,normal,velocity,film,T4,k4,.08f),
                       concentration*.5f*sinf(2*heading));
}
}
