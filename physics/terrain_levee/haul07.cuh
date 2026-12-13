#pragma once
// Sept. 1848 traffic apron. Local X east along quay, D inland, H above low
// water. Linear reflectances in/out. No UV, camera, clock, or placement ID.
// Called on already lit-material *parameters*, before one water-film pass.
#if defined(__CUDACC__) || defined(__CUDACC_RTC__)
# define A07 static __forceinline__ __device__
# define T07 __device__ __noinline__
#else
# include <cmath>
# define A07 static inline
# define T07 static inline
#endif
namespace haul07 {
A07 float clamp1(float t){return fminf(1.f,fmaxf(0.f,t));}
A07 float ease(float t){t=clamp1(t);return t*t*(3.f-2.f*t);}
A07 float range(float a,float b,float t){return ease((t-a)/(b-a));}
A07 float bell(float u){return exp2f(-1.442695f*u*u);}
A07 float grain(unsigned u){
    u^=u>>16;u*=0x7feb352du;u^=u>>15;u*=0x846ca68bu;u^=u>>16;
    return (u>>8)*0x1p-23f-1.f;
}
A07 float grit(float u,float v){
    float x=floorf(u),y=floorf(v);
    const unsigned h=unsigned(int(x))*0x63d83595u+unsigned(int(y))*0x9e3779b9u;
    const float a=ease(u-x),b=ease(v-y);
    float m=grain(h),n=grain(h+0x9e3779b9u);
    m+=a*(grain(h+0x63d83595u)-m);n+=a*(grain(h+0x63d83595u+0x9e3779b9u)-n);
    return m+b*(n-m);
}
// Positions from a least-squares fit to two physical cuts on Plate 2.
// Inputs are metres. The route bends where the grade changes at D=76.
struct Route {float lower,upper;};
A07 Route course(float d){
    float q=(fminf(80.f,fmaxf(30.f,d))-55.f)*.04f;
    float a=-9.13577f+q*(8.04771f+q*(1.04872f-2.85691f*q));
    float b=-12.70264f+q*(11.4171f+q*(.37173f-2.72937f*q));
    float t=range(71.5f,80.5f,d),back=(d-96.f)*.05f;
    return {a+t*(-4.85741f-1.29153f*back-a),b+t*(-6.12347f-1.86644f*back-b)};
}
// Coarse gates inlined separately so non-ground paths pay no field cost.
A07 bool onApron(unsigned kind,float x,float d,float h){
    if((kind!=8u&&kind!=19u&&kind!=31u)||d<=7.f||d>=135.f||x<=-127.f||x>=124.f||(x>10.f&&d>76.f))return false;
    return fabsf(h-.15f*d+.085f*fmaxf(d-76.f,0.f))<.153f;
}
template<class C>
T07 void tint(unsigned kind,float x,float d,float h,float fp,C& c,float& rough){
    const float z=h-.15f*d+.085f*fmaxf(0.f,d-76.f);
    float surround=range(7.f,24.f,d)*range(135.f,121.f,d)*range(-127.f,-99.f,x)*range(124.f,93.f,x)
        *range(.153f,.077f,fabsf(z))*(1.f-range(7.45f,10.0f,x)*range(73.5f,76.f,d));
    // Exclude live boot, wheel, print and splash patch. Boundaries well
    // outside pressure depressions. The strandline is outside this field.
    const float carriage=range(4.8f,1.18f,fabsf(d-108.f))*range(21.f,13.5f,fabsf(x+40.6f));
    surround*=1.f-carriage;
    if(surround<=0.f)return;
    const float xgrain=grit(x*.123f+d*.058f,d*.155f);
    const float slop=grit(x*.67f-d*.251f,d*.311f);
    float broken=grit(x*3.12f,d*3.49f)*range(.38f,.085f,fp);
    if(fp<.064f)broken+=.61f*grit(x*18.48f,d*16.7f)*range(.064f,.016f,fp);
    const float salt=slop+.53f*broken;
    const float upper=range(58.f,91.f,d);
    // Deposition occurs first in hollows. Canted rock shoulders remain
    // exposed, including submillimetre variations on the #35 IAS crowns.
    const float hollow=range(.022f,-.027f,z+.0077f*broken);
    const float open=1.f-hollow;
    float chalk=0.f,dark=0.f,polish=0.f;
    if(x<21.f){
        // Two measured converging cuts at the foot of Broadway. They
        // converge too rapidly for a single pair of iron tyres. Broken pale
        // material on the higher lip, bruised earth below. No geometry move.
        float q=fminf(1.f,fmaxf(-1.f,(d-55.f)*.04f));
        const Route path=course(d);
        const float t=range(19.f,36.f,d)*range(119.5f,102.f,d);
        float a=x-path.lower+.119f+.079f*xgrain+.072f*salt;
        float b=x-path.upper+.16f-.125f*slop+.057f*broken;
        const float smear=grit(a*5.22f,d*.228f);
        // A tyre can press out the fines or carry them forward. Broken
        // streaks elongate along the track rather than across the pitch.
        const float dragged=grit(a*.791f+.083f*d+2.13f,.087f*d-.125f*a);
        const float brake=grit(.138f*d,1.47f*a-.039f*d);
        const float wash=range(41.f,66.f,d)*range(109.f,94.f,d);
        const float black=clamp1(.887f+.107f*xgrain+.124f*salt+.113f*smear+.263f*brake);
        const float width=.448f+.108f*slop+.177f*hollow+.223f*dragged+.151f*wash;
        float slot=bell((a+.093f*brake)/fmaxf(.29f,width));
        float gutter=bell((b+.027f)/fmaxf(.19f,.318f+.116f*hollow+.115f*salt+.122f*wash));
        const float pressure=range(32.f,60.f,d);
        dark+=t*(black*(1.127f*slot+.109f*bell(a/1.11f))+
                 (.566f+.342f*pressure+.222f*slop+.086f*brake)*gutter+.058f*bell(b/.79f));
        dark+=t*.238f*bell((a-.09f)/.232f)*clamp1(.87f+smear+salt);
        dark+=t*.31f*wash*bell((a+.43f-.226f*salt)/.37f)*clamp1(.55f+slop+.28f*broken);
        polish+=t*clamp1(.72f*slot+.58f*gutter);
        // Fine carbonate dust carried down the shoulder by shallow
        // runoff. Wheel loads open a darker set of discontinuous bypasses.
        const float shoal=bell((a-4.296f+.624f*slop+.852f*xgrain)/5.28f);
        const float rail=grit((a-.087f*slop)*2.67f,.157f*d+.08f*a);
        const float pale=clamp1(.78f+.202f*brake+.174f*rail+.129f*slop);
        chalk+=t*(.66f*shoal*pale+.853f*bell((b+.607f+.083f*broken)/.351f)*clamp1(.86f+.74f*salt-.227f*smear));
        chalk+=t*(.317f+.116f*broken)*bell((a+.878f)/.43f)*range(31.f,52.f,d);
        dark+=t*(.118f+.19f*brake+.127f*rail+.063f*salt)*shoal;
        dark+=t*(.12f+.341f*clamp1(.43f+dragged+.37f*salt))*bell((a-7.746f+.139f*slop-.065f*(d-62.f))/.247f);
        dark+=t*(.156f+.104f*slop)*bell((a-9.313f-.071f*(d-62.f))/.46f);
        // The apron continues below the swept edge toward the packets.
        float low=bell((a-16.716f+.93f*xgrain-.103f*(d-53.f))/5.938f);
        dark+=t*(.267f+.111f*salt+.115f*dragged)*low;
        // Secondary passing wheels. Approx. 1.51 m track, partially erased
        // at the crossing and with a different curvature from either cut.
        const float r=a-2.266f-.095f*xgrain-.374f*q*q;
        dark+=t*(.16f+.077f*salt)*bell((fabsf(r)-.774f)/(.153f+.039f*slop));
        const float f=x+69.8836f-.8977f*(d-55.f);
        const float bank=f+.882f*xgrain+.477f*salt;
        const float arc=range(42.f,81.f,d)*range(136.f,114.f,d);
        const float dust=grit(bank*.735f,d*.091f);
        // Broad fans of limestone flour and the darker curve below
        // the ridge of delivered stone near Front Street.
        chalk+=arc*bell(bank/(8.73f+1.24f*slop))*(.512f+.225f*dust+.167f*salt);
        chalk+=arc*bell((bank-4.9f)/7.15f)*.109f;
        dark+=arc*(.283f+.194f*dust)*bell((bank+5.94f)/1.22f);
        dark+=arc*(.206f+.15f*slop)*bell((bank-10.44f)/1.05f);
        dark+=range(52.f,73.f,d)*range(124.f,91.f,d)*(.451f+.177f*xgrain+.091f*slop)*bell((bank-18.6f)/11.62f);
        chalk+=range(79.f,110.f,d)*(.229f+.164f*dust+.079f*slop)*bell((bank+12.32f)/7.63f);
        float ridge=d-108.42f-.616f*(x+64.f)+.297f*salt;
        dark+=.254f*bell(ridge/2.19f)*range(-84.f,-71.f,x)*range(-46.f,-55.f,x);
    }
    // Compressed gravel and churned spill in front of Cassilly's stores.
    const float east=range(6.f,16.f,x)*range(25.f,62.f,d);
    if(east>0.f){
        float u=x-.437f*(d-62.f)+.384f*slop+.261f*broken;
        float yard=bell((u-25.f)/6.33f)+bell((u-48.f)/4.12f)+bell((u-80.f)/7.19f);
        dark+=east*(.19f+.171f*slop+.163f*yard);
        chalk+=east*(.26f+.117f*salt)*bell((u-37.f)/4.2f);
    }
    const float age=range(9.f,37.f,d);
    dark+=age*(.059f+.042f*upper+.13f*xgrain+.053f*slop+.045f*broken);
    dark=surround*clamp1(dark*(.925f+.154f*hollow+.040f*broken));
    chalk=surround*clamp1(chalk*(.89f+.126f*open+.226f*broken+.106f*xgrain))*(1.f-dark);
    // Mix powdered carbonate into dry pores, then darken with fine
    // iron-bearing silt. Keep original albedo variation within both terms.
    const float mud=kind==31u?.32f:kind==19u?.73f:1.f;
    const float veil=chalk*mud;
    const float wear=dark*(kind==31u?.55f:1.f);
    const float white=.87f+.138f*slop+.213f*broken;
    const float gritRed=.016f+.009f*open+.006f*broken;
    c.x=(c.x+veil*(.543f*white-c.x))*(1.f-.931f*wear)+gritRed*wear;
    c.y=(c.y+veil*(.48f*white-c.y))*(1.f-.949f*wear)+gritRed*.754f*wear;
    c.z=(c.z+veil*(.399f*white-c.z))*(1.f-.958f*wear)+gritRed*.505f*wear;
    rough=rough*(1.f-.313f*polish*surround)+(1.f-rough)*.097f*veil;
}
// Fourth Street. Rivers of iron tire traffic turn downhill at the
// crossing. Lateral signed distance is measured from a route centre.
// Wheel spacing comes from the 1.498 m track of the two-wheeler.
struct Trace07 {float wear,margin,bed;};
A07 Trace07 fourth(float x,float d){
    if(x < -334.f||x > -157.f||d < 527.f||d > 548.5f)return {};
    float a=x+275.2f,b=d-530.86f;
    float along=.82308f*a+.56792f*b,side=.56792f*a-.82308f*b;
    float edge=range(527.f,530.6f,d)*range(548.5f,543.68f,d)
                *range(-334.f,-321.f,x)*range(-157.f,-188.f,x);
    float t=grit(.296f*a,.743f*b),s=grit(2.56f*a,2.26f*b);
    float cut=grit(4.87f*a,12.54f*b);
    // On the crossing the wheel runs nearly true over the first
    // 7 metres. Beyond it traces of earlier turns spread out in a fan.
    float passing=range(-9.8f,-4.8f,along)*range(21.8f,10.47f,along);
    float wide=side+.042f*grit(.56f*along,9.7f)+.0069f*fmaxf(0.f,along-4.9f)*fmaxf(0.f,along-4.9f);
    float e=(fabsf(wide)-.749f+.014f*s+.013f*cut)/(.134f+.031f*t);
    float pressure=passing*bell(e)*(.81f+.157f*t+.077f*s);
    float shoulder=passing*bell((fabsf(e)-1.37f)/.65f);
    // Longitudinal tracks overlap successive slightly different wheel
    // gauges. Accumulated silt lies in bands in the settled joints.
    float r=a*.022f;
    float line=b-3.149f+.387f*sinf(.127f*a+.281f)+.082f*grit(.167f*a,3.28f);
    float spread=.069f*grit(.074f*a,.213f*b)+.038f*s+.021f*cut;
    float c=(fabsf(line)-.787f+spread)/(.195f+.042f*t+.014f*s);
    float age=clamp1(.709f+.372f*grit(.084f*a,1.8f*b)+.184f*t+.123f*s);
    pressure+=age*(.76f*bell(c)+.22f*bell(c*.54f));
    shoulder+=age*bell((fabsf(c)-1.51f)/.81f);
    // Older, interrupted path on the uphill side of the crown.
    float back=b-7.067f-.476f*sinf(2.3f*r+.771f)-.23f*grit(.099f*a,-.31f);
    float swept=clamp1(.478f+.27f*t+.39f*grit(.139f*a,.38f*b));
    pressure+=swept*bell((fabsf(back)-.755f+.8f*spread)/.29f);
    float wear=edge*clamp1(pressure),rim=edge*clamp1(shoulder);
    return {wear,rim,.0042f*rim-.0187f*wear};
}
template<class C>
T07 void powder(unsigned k,float x,float d,float h,float fp,C& c,float& rough){
    Trace07 print=fourth(x,d);
    if(print.wear+print.margin<.0004f)return;
    float f=grit(8.37f*x,17.4f*d);
    float grit0=grit(31.f*x,49.f*d)*(1.f-range(.013f,.049f,fp));
    float hollow=range(.034f,-.011f,h-(15.56f+.03f*(d-140.f))-print.bed);
    float mud=clamp1((k==19u?.91f:k==31u?.763f:.436f)+.327f*hollow+.177f*f+.144f*grit0);
    float mix=print.wear*clamp1(.361f+.803f*mud+.186f*f+.212f*grit0);
    float ferric=.047f+.017f*grit0+.013f*f;
    float dust=print.margin*(.072f+.042f*f);
    c.x=(1.f-.733f*mix)*c.x+.57f*mix*ferric+dust*(.248f-c.x);
    c.y=(1.f-.787f*mix)*c.y+.382f*mix*ferric+dust*(.197f-c.y);
    c.z=(1.f-.819f*mix)*c.z+.238f*mix*ferric+dust*(.146f-c.z);
    rough=rough*(1.f-.236f*mix*(1.f-hollow))+.029f*print.margin;
}
template<class C>
A07 void apply(unsigned kind,float x,float d,float h,float fp,C& c,float& rough){
    if(onApron(kind,x,d,h))tint(kind,x,d,h,fp,c,rough);
    if(d>527.f&&d<548.5f&&x< -157.f&&x> -334.f&&
       (kind==8u||kind==19u||kind==31u||kind==2u)&&fabsf(h-(15.56f+.03f*(d-140.f)))<.174f)
       powder(kind,x,d,h,fp,c,rough);
}
}
#undef A07
#undef T07
