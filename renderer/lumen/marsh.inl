// Solar next-event path via a patch of the moving water. Sample a spherical
// Gaussian around the mirrored sun, then transport over the two true visible
// segments. No emissive textures, no duplicated term in the sky integrator.
RT_DEVICE float angularDensity(float c,float k){
 return (k/(2*pi))*expf(k*fminf(0.f,c-1));
}
RT_DEVICE float unfilteredEnergy(V p,float fp,float mu,float cosAngle){
 float variance=1.f/13600.f;
 if(sc.river){
    float4 shore=ohio::bank(sc.river,p.x);
    float gain=ohio::shelter(p.x,-p.y,fminf(-p.y-shore.x,shore.y+p.y),sc.time);
    float base=1-ohio::fade((fp-.28f)*.44f);
    float slopes=(1-base*base)*sq(.01159f);
    #pragma unroll
    for(int i=1;i<=3;i++){
       float g=1-ohio::fade(fp*(33.f/ohio::period(i)));
       float rms=i==1?.01905f:(i==2?.01748f:.00863f);
       slopes+=(1-g*g)*sq(gain*rms);
    }
    variance+=2*(1+mu*mu)*slopes;
 }
 return pi*angularDensity(cosAngle,1/variance);
}
#include "caustics.inl"
RT_DEVICE V glancingControl(V p,V n,V ng,float fp,float eps,float a,float b){
 if(!sc.river||p.z<.022f||p.y>p.z*1.33f+4.f||p.y< -640.f)return 0;
 V l=V(sc.sun.x,sc.sun.y,-sc.sun.z);
 if(dot(ng,l)<-.22f)return 0;
 constexpr float k=316.f;
 float c=1+logf(fmaxf(1.e-8f,a))/k;
 float az=tau*b;
 V d=l*c+around(l,cosf(az),sinf(az))*sqrtf(fmaxf(0,1-c*c));
 float nl=dot(n,d);
 if(d.z>-.15f||nl<=0||dot(ng,d)<=0)return 0;
 V o=p+ng*eps;
 float t=-o.z/d.z;
 V q=o+d*t;
 float4 bank=ohio::bank(sc.river,q.x);
 if(q.x< -768.f||q.x>2559.f||-q.y<bank.x||-q.y>bank.y)return 0;
 // Damped Newton iteration against the actual wave height and derivatives.
 float4 wave;
 #pragma unroll
 for(int j=0;j<2;j++){
    wave=ohio::surface(sc.river,q.x,-q.y,sc.time,fp);
    float der=d.z-d.x*wave.y+d.y*wave.z;
    t+=(wave.x-q.z)/fminf(-.044f,der);
    q=o+d*t;
 }
 if(t<=.003f)return 0;
 V norm=unit(V(-wave.y,wave.z,1));
 V outgoing=reflect(d,norm);
 float angle=dot(sc.sun,outgoing),mu=sat(-dot(d,norm));
 float radiance=unfilteredEnergy(q,fp,mu,angle)*ohio::fresnel(mu);
 if(radiance<1.e-9f||blocked(o,d,t-.0004f)||blocked(q+norm*.0004f,sc.sun,750.f))return 0;
 V beam=sunPower(q);
 return beam*(radiance*nl/(pi*angularDensity(c,k)));
}
