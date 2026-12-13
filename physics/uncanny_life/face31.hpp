#pragma once
// module skull, module throat, lid and lash revisions. See face_bundle.py.
// cranial.hpp  SHA256 7d3aefe36beba63a084ab8213e2de7cca4ca57965eb155bd452a0264d9e04e0b
// Include after the declaration of life28::Head. Unit is the metre.
// The neck and both pinnae are displacements of the same closed skull.
// The existing ocular surfaces, vermilion and hairline sample h.at().
namespace sculpt31 {
inline double ridge(double x){return exp(-x*x);}
inline double spot(double a,double b){return exp(-a*a-b*b);}
inline double angular(double a){return atan2(sin(a),cos(a));}
inline double auricle(double x,double y,double s){
 // Roll the helix around the concha. A forked antihelix, intertragal notch,
 // scapha, tragus and lobule create soft shadow rather than concentric tubes.
 double u=(x+.014+.19*(y+.013))/.0155;
 double v=(y+.016+.0011*s)/.0302;
 double r=hypot(u*(1.-.18*v),v);
 double rim=.0057*ridge((r-.875)/.192)*(1.-.56*spot((u-.72)/.39,(v+.29)/.24));
 double bowl=.0115*ridge(r/.93)-.0064*spot((u-.082)/.398,(v+.043)/.44);
 double fork=.0047*spot((u+.354-.52*v*v)/.13,(v-.084)/.478)
           +.0031*spot((v-.353-.24*u)/.107,(u-.035)/.45);
 return (.56+.44*smooth((v+1.03)/.87))*(rim+bowl+fork)+.0041*spot((u-.464)/.19,(v+.174)/.183)
      +.0039*spot((u-.194)/.59,(v+.76)/.412)-.003*spot((u-.18)/.19,(v+.277)/.091);
}
}
// features.hpp  SHA256 ce36483a568a869688412fbb50136660ed2bc6e74e3bf5c74fb20aff906f68f8
// All measurements are in the local eye-line frame (+X forward, +Y up).
// The aperture coordinate is a material coordinate, independent of gaze.
namespace sculpt31 {
struct EyeLine {
 double lateral=0,height=0;
};
struct Eyelid {
 double s,z,y,a,w,lo,hi;
 template<class H>
 Eyelid(const H& h,double reference){
  s=reference>=0?1.:-1.;
  z=s*(.0316+.00057*s*sin(h.q)+.00044*cos(h.q*.7));
  y=.00028+s*.00063*cos(h.q);
  a=(reference-z)*s/.01462;
  w=pow(max(.0016,1-a*a),.67);
  double slope=y+.00129*a-.00066*a*a+.00026*sin(3.6*a+h.q);
  double lift=(.018+.982*h.open)*w;
  lo=slope-.00364*w+.00062*h.alert*w-.00033*w*a;
  hi=lo+(.00874-.00134*a-.00083*a*a+.00039*s*cos(h.q))*lift;
 }
 double height(double j)const{
  // A continuous rectangular lattice whose central rows follow both
  // eyelid margins. Keep the upper lid moving over a stable corneal apex.
  double neutral=-.018+.036*j/74.;
  double v=j<23?(j/23.):j<=51?(j-23)/28.:(j-51)/23.;
  // Retain a resolved grid as the aperture closes. Samples outside
  // the actual opening then belong to the moving tarsal skin.
  double pad=.5*max(0.,.00321-(hi-lo));
  double bottom=lo-pad,top=hi+pad;
  double grid=j<23?-.018+(.018+bottom)*v*(1.58-.58*v)
             :j<=51?bottom+(top-bottom)*v:top+(.018-top)*v*(.42+.58*v);
  return neutral+(grid-neutral)*smooth((1.38-abs(a))/.36);
 }
};
template<class H>inline V cornea(const H& h,const Eyelid& e,V p,EyeLine gaze){
 if(abs(e.a)>1.46||abs(p.y)>.023||p.x<.031)return p;
 double d=max(e.lo-p.y,p.y-e.hi);
 double arc=(p.y-e.y)/.008;
 double top=p.y>.5*(e.hi+e.lo);
 double fall=top?.00885:.0109;
 double outer=max(0.,abs(e.a)-.976)*.0146;
 double edge=hypot(max(d,0.),outer);
 double lens=hypot(p.z-e.z-gaze.lateral,p.y-e.y-gaze.height);
 double bulb=.09289+.00073*e.s*cos(h.q)-.00352*e.a-.00641*e.a*e.a-.00183*arc*arc;
 double apex=.00121*ridge(lens/.00513);
 double rim=(top?.00153:.00096)*ridge((d-.0013)/.00179)
           +.00043*ridge((d-.00018)/.00034);
 double fold=top?-.00074*ridge((d-.0053+.0012*e.a)/.00057)
                :-.00059*ridge((d-.0041-.00061*sin(4*e.a))/.0008);
 double blend=(1.-smooth(edge/fall))*smooth((1.405-abs(e.a))/.386);
 double x=bulb+apex+rim+fold*e.w;
 p.x+=(x-p.x)*blend;
 return p;
}
template<class H>
inline V opticTone(const H& h,Eyelid e,EyeLine gaze,V p,V base,bool& wet){
 if(abs(e.a)>1.42||abs(p.y)>.021||p.x<.038)return base;
 double d=max(e.lo-p.y,p.y-e.hi);
 double canthus=max(abs(e.a)-1.,0.)*.015;
 double inside=(1.-smooth((d+.000029)/.000125))*(1.-smooth(canthus/.00054));
 double lower=p.y<e.lo;
 double line=e.w*ridge((d-.00048)/.00045);
 double lacrimal=spot((e.a+.93)/.091,(p.y-e.y+.001)/.00163);
 base=base*(1.-.17*e.w*ridge((d-.005+.001*e.a)/.00068));
 base=mix(base,V{146,68,57},.43*line+.43*lacrimal);
 if(d>0&&!lower)base=base*(1-.48*line);
 if(inside<.001)return base;
 wet=inside>.85;
 double x=p.z-e.z-gaze.lateral+.00027*e.s,y=p.y-e.y-gaze.height;
 double r=hypot(x,y),angle=atan2(y,x);
 double iris=.00586+.00014*cos(h.q),pupil=.00209+.00026*sin(h.q)+.00023*h.alert;
 double vessel=0.;
 for(int j=0;j<4;j++){
  double branch=y-.00191*(j-1.62)+.00021*sin(1135*x+j+h.q)+.00038*cos(430*x-j);
  vessel+=ridge(branch/.00013)*smooth((abs(x)-.006)/.006);
 }
 double tint=.85+.136*e.w-.121*ridge((p.y-e.hi)/.0018);
 V sclera=V{194,178,163}*tint+V{13,-18,-19}*vessel;
 sclera=mix(sclera,V{169,95,85},.76*lacrimal+.36*ridge((e.a-.995)/.24));
 double fibril=.76+.131*sin(37*angle+.47*cos(823*r))+.072*cos(angle*57+515*r)
           +.11*ridge((r-.0039+.00023*cos(17*angle))/.00042)+.09*sin(angle*23-r*681);
 V pigment=mix(V{91,61,36},V{78,79,51},.5+.45*sin(4.3*h.q))*fibril;
 pigment=mix(pigment,V{26,20,16},smooth((r-iris+.00095)/.00069));
 pigment=mix(V{9,7,6},pigment,smooth((r-pupil+.00014)/.00024));
 V c=mix(pigment,sclera,smooth((r-iris+.0001)/.00034));
 return mix(base,c,inside);
}
// A shallow mouth aperture follows the same facial mesh through lip motion.
// Dark pigment ends at the alar rim, with no coplanar nostril plates.
template<class H>inline V expression(const H& h,V p){
 if(p.x<.006)return p;
 double y=p.y,z=p.z,a=abs(z);
 double side=z>0?1.:-1.,gate=smooth((p.x-.012)/.037);
 double n=(a-.00973)/.00405,t=(y+.0383-.00117*n-.00032*side)/.00193;
 double nose=hypot(n,t);
 double w=1-smooth((a-.0156)/.0112);
 double d=y-h.mouth(z),slit=.00029+.5*h.part;
 double top=.0052+.00128*ridge((a-.006)/.0045)-.00062*ridge(a/.0023);
 double lip=(abs(d)-slit)/((d>0?top:.00652)*(.28+.72*w));
 double bow=.00296*ridge((lip-.36)/.62)+.00037*ridge((lip-.91)/.114);
 double cheek=.00762*spot((a-.044)/.023,(y+.021)/.015)+.0037*spot((a-.051)/.018,(y+.005)/.028);
 double chin=.00436*spot(z/.022,(y+.087)/.01)-.00315*spot(z/.015,(y+.073)/.004);
 double crease=.00084*ridge((a-.017+(y+.041)*.64)/.0031)*ridge((y+.053)/.012);
 double surface=.00032*sin(148*z+49*y+h.q)*sin(78*y+h.q);
 double notch=.0039*ridge(nose/.74)-.00092*ridge((nose-1.24)/.27);
 p.x+=gate*(w*(bow-.00146*ridge(d/(slit+.00031)))+chin-cheek-crease-notch+surface);
 return p;
}
template<class H>inline V complexion(const H& h,V p,V dye){
 if(p.x<.026)return dye;
 double y=p.y,z=p.z,a=abs(z),side=z>0?1.:-1.;
 double n=(a-.00973)/.00405,t=(y+.0383-.00117*n-.00032*side)/.00193;
 double r=hypot(n,t);
 double nares=1.-smooth((r-.54)/.59);
 dye=mix(dye,V{34,16,12},nares);
 dye=dye*(1.+.077*ridge((r-1.24)/.23));
 double w=1.-smooth((a-.0156)/.0112);
 double d=y-h.mouth(z),slit=.00029+.5*h.part;
 double ht=(d>0?.0052+.00128*ridge((a-.006)/.0045)-.00062*ridge(a/.0023):.00652)*(.28+.72*w);
 double line=abs(d)-slit;
 double crease=.039*sin(z*2411+2.3*d/.003+.7*sin(537*z))+.029*sin(z*1153-2*d/.004);
 V lip=mix(dye,V{152,71,62},.49)*(1.+crease+(d>0?-.089:.049));
 lip=mix(V{46,20,16},lip,smooth((line+.00038)/.0012));
 dye=mix(dye,lip,(1-smooth((line/ht-.69)/.45))*sqrt(w));
 return dye;
}
}

namespace sculpt31 {
template<class Head>
inline V throat(const Head& h,V p,double a,double y,double nod,double yawAngle){
 double c=cos(a),s=sin(a);
 if(y>=-.067)return p;
 double v=sat((y+.185)/.126);
 double band=.0041*ridge((abs(a)-.38-1.03*v)/.142)*ridge((v-.53)/.47);
 double throat=.0043*spot(a/.33,(v-.493)/.125);
 double larynx=.0021*spot(a/.17,(v-.517)/.069);
 double hollow=-.0043*spot((abs(a)-.91)/.37,(v-.21)/.31);
 double ten=band+throat+larynx+hollow+.0014*sin(a*3+v+h.q);
 V neck{-.019+.003*v+(.061+.009*pow(1-v,3)+ten)*c,y,(.055+.011*pow(1-v,3)+ten)*s};
 double w=1-smooth((v-.06)/.81);
 V axis{-.023,0,0};
 V rotated=axis+pitch(-nod*w)(yaw(-yawAngle*.24*w)(neck-axis));
 neck=mix(neck,rotated,1.-smooth((y+.139)/.034));
 // Extend the angle of the mandible into the lateral neck. A skull
 // section alone would narrow too fast under the chin.
 double low=smooth((-.068-y)/.036);
 double basal=(.0548+.0023*sin(h.q))*(h.female?.954:1.);
 p.z+=(s*basal-p.z)*low;
 p.x+=(.009+.076*c-p.x)*low*(1.-smooth((c+.196)/.886));
 double flare=ridge((y+.086)/.012);
 p.z*=1+.046*flare;
 p.x+=.0011*flare-.001*ridge((y+.067)/.006);
 p.y=y;
 // The anterior mandibular edge rolls under the chin more quickly than
 // the posterior ramus returns to the sternomastoid.
 double front=smooth((c+.19)/1.171);
 double blend=smooth((y+.122+.004*front)/(.055-.012*front));
 return mix(neck,p,blend);
}
template<class H>
inline V follicle(const H& h,double z,double y,double nod,double yawAngle){
 int s=z>0?1:-1;double l=0,r=1.47;
 for(int j=0;j<12;j++){
  double a=(l+r)*.5;
  V p=throat(h,h.relief(h.f.contour(s*a,y)),s*a,y,nod,yawAngle);
  if(abs(p.z)>abs(z))r=a;else l=a;
 }
 double a=(l+r)*.5*s;
 return expression(h,throat(h,h.relief(h.f.contour(a,y)),a,y,nod,yawAngle));
}
template<class Head>
inline void cranium(Mesh&m,const Head& h,C skin,bool cap,double nod=0.,double yawAngle=0.,const EyeLine* aims=nullptr){
 constexpr int n=448,rows=256;
 int first=m.verts.size();
 vector<V> vertices;vertices.reserve((rows+1)*n);
 vector<V> dye;dye.reserve((rows+1)*n);
 auto channel=[](double v){return unsigned(clamp(lround(v),0l,255l));};
 V base{double(skin>>16),double(skin>>8&255),double(skin&255)};
 // Distribute angular samples around the face, both ears and the occiput.
 // Interpolate a monotone table. Mirror only topology, not facial relief.
 for(int j=0;j<=rows;j++){
  for(int i=0;i<n;i++){
   int k=min(i,n-i);
   double a=k<=41?.215*k/41:k<=131?.215+.487*(k-41)/90:
            k<=158?.702+.68*(k-131)/27:k<=201?1.382+.589*(k-158)/43:
            1.971+(pi-1.971)*(k-201)/23;
   double sign=i<=n/2?1.:-1.;a*=sign;
   double c=cos(a),s=sin(a),side=abs(s);
   Eyelid eye(h,.075*s);
   EyeLine aim=aims?aims[sign>=0]:EyeLine{};
   double y=j<=25?-.185+.076*j/25:j<=45?-.109+.036*(j-25)/20:
            j<=86?-.073+.026*(j-45)/41:j<=123?-.047+.019*(j-86)/37:
            j<=134?-.028+.010*(j-123)/11:j<=208?eye.height(j-134):
            j<=228?.018+.024*(j-208)/20:.042+.081*(j-228)/28;
   double jaw=smooth((y+.111)/.027);
   V p=h.relief(h.f.contour(a,max(-.101,y)));
   p=throat(h,p,a,y,nod,yawAngle);
   p=cornea(h,eye,expression(h,p),aim);
   if(cap&&p.y>.041){
    double shrink=smooth((p.y-.041)/.071);
    p.y-=.021*shrink;p.x*=1-.14*shrink;p.z*=1-.17*shrink;
   }
   double ear=side>.85?auricle(p.x,y,sign):0;
   p.z+=sign*ear;
   double z=abs(p.z),face=smooth((p.x-.029)/.044);
   double hollow=spot((z-.032)/.021,(y+.002)/.011);
   double flush=spot((z-.041)/.022,(y+.026)/.022)+.51*spot(z/.018,(y+.032)/.013);
   double tone=1-face*(.208*hollow+.12*spot(z/.017,(y+.04)/.008))
      -.102*ridge((y+.104)/.017)*max(c,0.)+.031*sin(a*7+84*y+h.q)*sin(12*a-61*y);
   double stubble=h.female?0.:.219*smooth((-.046-y+.013*side)/.034)*jaw;
   V col=mix(base*tone,V{60,53,51},stubble);
   col=col+V{9,-5,-4}*(face*flush+ear*60);
   bool wet=false;
   col=opticTone(h,eye,aim,p,complexion(h,p,col),wet);
   vertices.push_back(p);dye.push_back(col);
   int id=m.point(p);m.rest(id,(wet?14.:12.)+p.z,y);
  }
 }
 auto tri=[&](int a,int b,int c){
  V rgb=(dye[a]+dye[b]+dye[c])*(1./3);
  m.tri(first+a,first+b,first+c,channel(rgb.x)<<16|channel(rgb.y)<<8|channel(rgb.z),14);
 };
 for(int j=0;j<rows;j++)for(int i=0;i<n;i++){
  int a=j*n+i,b=j*n+(i+1)%n;
  tri(a,a+n,b+n);tri(a,b+n,b);
 }
 for(int end:{0,1}){
  int v=end*rows*n;
  V center{};
  for(int i=0;i<n;i++)center=center+vertices[v+i]*(1./n);
  int hub=m.point(center+Y*(end?.0014:-.0014))-first;
  m.rest(first+hub,12.,center.y);
  dye.push_back(base);
  for(int i=0;i<n;i++){
   int a=v+i,b=v+(i+1)%n;
   if(end)swap(a,b);
   tri(hub,a,b);
  }
 }
}
}

// front.hpp  SHA256 57fb1932c086f1f77587b1e0facce2b75c27e4d2ec4fd89d3f6cedf6256a4f0b
// Call in the eye-line frame, preserving module's gaze, blink and speech.
namespace sculpt31 {
template<class H>
inline void front(Mesh&m,const H& h,C skin,C hair,bool cap,double nod,double yawAngle,EyeLine* aims){
 cranium(m,h,skin,cap,nod,yawAngle,aims);
 auto strand=[&](int n,double width,C color,auto point,V along){
  int begin=m.verts.size();
  for(int j=0;j<=n;j++){
   double u=j/double(n);V p=point(u),b=along*max(.000072,width*(1-.79*u));
   m.point(p-b);m.point(p+b);
   int a=begin+j*2;
   if(j)m.quad(a-2,a-1,a+1,a,color,22);
  }
 };
 for(int side:{-1,1}){
  double s=side;
  for(int d:{-1,1})for(int j=0;j<(d>0?83:48);j++){
   double g=rand01(j+173*side+41*d);
   double u=.092+.848*(j+g)/(d>0?83.:48.);
   double z=s*(.0316+.00057*s*sin(h.q)+.00044*cos(h.q*.7)+.01462*(2.*u-1));
   Eyelid eye(h,z);
   double y=(d>0?eye.hi:eye.lo)+d*.00051;
   V p=cornea(h,eye,expression(h,h.at(z,y)),aims[side>0]);
   double len=(d>0?.00598:.00385)*(.53+.63*g)*sin(2.6*u+.12);
   strand(4,.000052+.000034*g,tint(hair,.66+g*.39),[&](double v){
    return p+X*(len*v-.000076-.00087*v*v)+Y*(d*len*(.88*v*v-.29*v))+Z*(len*(u-.1)*.36*s*v);
   },Z);
  }
  for(int j=0;j<258;j++){
   double g=rand01(71+j+side*19),w=rand01(13+j+side*37),f=(j+w)/258.;
   double z=.011+.038*f,y=.0116+.0021*h.alert*(1.-.64*f)+.005*sin(f*3.04)
      +(.0054-.0024*f)*(g-.5)-.002*f+.0014*s*sin(h.q);
   strand(4,.000093+.000099*w,tint(hair,.69+.68*g),[&](double v){
    double zz=s*(z+(.004+.004*w)*v),yy=y+v*(.0035-.007*f)+.00081*sin(pi*v);
    return expression(h,h.at(zz,yy))+X*(-.00013+.00042*v+.00074*sin(pi*v));
   },Y);
  }
 }
}
}
