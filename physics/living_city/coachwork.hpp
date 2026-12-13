#pragma once
#include "horse.hpp"
#include "suspension.hpp"
#include "wheelwright.hpp"

// Closed two-horse carriage inspired by the curved lower body, high windows
// and separate driver's box in the I. & B. Bruce engraving at CHPL POI 7.
// Green-black shellac, russet lining and pinstriping are reconstruction.
namespace coachwork {
constexpr C shell=0x344039, trim=0x30251e, stripe=0x9c7241;
constexpr double mid=-3.419;
double polygon(double x,double z,double q){
 return pow(pow(abs(x),q)+pow(abs(z),q),-1./q);
}
template<size_t N>void mould(Mesh&m,const Ring(&p)[N],C dye,int kind,double exponent,int n=48){
 int first=int(m.faces.size());
 int begin=int(m.verts.size());
 m.surface(n,N-1,dye,kind,[&](double u,double v){
  Ring a=p[lround(v*(N-1))];
  double x=cos(tau*u),z=sin(tau*u),scale=polygon(x,z,exponent);
  return V{a.x+a.rx*x*scale,a.y,a.z+a.rz*z*scale};
 },true,false);
 // Leather and lacquer both split the longitudinal UV seam. The cap
 // belongs to its actual rim even when that extra column is present.
 int pitch=(int(m.verts.size())-begin)/N;
 for(int end:{0,1}){
  int i=end*(N-1),a=m.point({p[i].x,p[i].y,p[i].z});
  for(int k=0;k<n;k++){
   int b=begin+i*pitch+k,d=begin+i*pitch+(k+1)%pitch;
   m.tri(a,end?d:b,end?b:d,dye,kind);
  }
 }
 for(int i=0;i<n;i++)for(int j=0;j<int(N)-1;j++){
  double fade=.961+.048*rand01(i*91+j)+.041*rand01(i*313);
  C c=tint(dye,fade);
  for(int k:{0,1})m.colors[first+2*(i+j*n)+k]={uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
 }
}
constexpr Ring tub[]={{.801,.383,.413,mid+.061},{.823,.487,.477,mid+.062},
 {.852,.541,.509,mid+.04},{.962,.693,.564,mid+.006},{1.096,.788,.602,mid},
 {1.259,.847,.627,mid},{1.386,.859,.632,mid},{1.421,.851,.634,mid}};
V cove(double x,double y,double s,double spacing=0){
 Ring p=section(tub,y);
 double z=p.rz*pow(max(0.,1.-pow(abs(x-p.x)/p.rx,6)),1./6);
 return {x,y,s*(z+spacing)};
}
void lamp(Mesh&m,V p,int s){
 auto here=m.local({p});
 m.cord({{-.049,-.131,-.089*s},{-.032,-.173,-.029*s},{0,-.149,0},{0,-.033,0}},.01,0x48382a,12);
 m.loft({{-.103,.03,.03},{-.077,.038,.038},{-.063,.058,.058},{-.052,.063,.063}},0x81582e,12,8);
 m.loft({{-.056,.056,.056},{.064,.072,.072}},0x736040,6,8);
 for(int j=0;j<8;j++){
  V a{cos(tau*j/8),0,sin(tau*j/8)};
  m.rod(a*.057-Y*.057,a*.072+Y*.063,.0032,brass,12,5);
 }
 m.loft({{.062,.077,.077},{.071,.077,.077},{.107,.046,.046},{.11,.031,.031},
   {.149,.026,.026},{.154,.031,.031},{.164,.011,.011}},0x765a38,12,12);
 m.oval({0,.168,0},{.011,.014,.011},brass,12,9,5);
}
void door(Mesh&m,int s){
 // Pressed door panels follow the curved body instead of intersecting it
 // with flat blanks. Offset the exterior independently of the weather seal.
 auto panel=[&](double u,double v,double inset=0.){
  double x=mid+.042+(.594+.065*v)*(u-.5);
  double y=.914+v*.456+.042*pow(abs(2*u-1),3)*(1-v);
  double bead=.007*gaussian((min({u,v,1-u,1-v})-.083)/.036);
  return cove(x,y,s,.017+.016*sin(pi*u)*sin(pi*v)+bead+inset);
 };
 m.surface(28,18,0x4c4434,25,[&](double u,double v){return panel(u,v);},false);
 for(double k:{0.,1.}){
  for(double a:{.002,.087}){
   double e=k?1-a:a;
   m.sweep(15,a<.01?.009:.0024,a<.01?trim:stripe,25,[&](double u){return panel(u,e,.003);},6);
   m.sweep(15,a<.01?.009:.0024,a<.01?trim:stripe,25,[&](double v){return panel(e,v,.003);},6);
  }
  V hinge=panel(.008,.18+k*.62,.01);
  m.rod(hinge-Y*.03,hinge+Y*.03,.011,0x846245,12);
 }
 V h=panel(.91,.864,.018);
 m.rod(h,h+Z*(s*.033),.019,brass,12,9);
 m.oval(h+Z*(s*.036)-X*.025,{.061,.012,.014},0x9d7240,12,14,6);
 // Directional cuts through the finish, concentrated at the exposed sill.
 for(int j=0;j<91;j++){
  double a=rand01(j+378*s);
  double b=.017+.92*pow(rand01(413+j),3);
  double width=.002+.019*rand01(411+j*3);
  double d=.005+.014*rand01(915+j);
  C dye=j%3?0x6c5238:0x322c24;
  m.patch(panel(a,b,.0016),panel(a+width,b+.005,.0016),panel(a+width*.62,b+d*.64,.002),panel(a-.003,b+d,.0016),dye,25);
 }
}
void canopy(Mesh&m,int s,const ride::State& sprung,double t){
 // The side light is open. Individually folded curtains leave a sightline
 // through the interior, interrupted by curved stiles and covered seats.
 for(int i:{0,1,2,3}){
  double end=i==0||i==3?1:0;
  double sign=i<2?-1:1;
  double x=mid+(end?.766*sign:.323*sign+.042);
  auto post=[&](double u){
   return V{x+sign*end*(.056*u-.016*sin(pi*u)),1.399+.796*u,
             s*(.609-.049*end+.034*u-.024*u*u+.009*sin(pi*u))};
  };
  m.sweep(14,.043-.009*end,trim,25,post,9);
  m.sweep(14,.0051,stripe,25,[&](double u){return post(u)+Z*(s*(.042-.008*end));},6);
  if(end){
   m.surface(18,15,0x332621,24,[&](double u,double v){
    return post(v)+V{.018*sign+.052*sign*sin(u*1.415),0,-s*.122*u};
   },false);
  }
 }
 auto curtain=[&](double u,double v){
  double pinch=.58*gaussian((v-.39)/.195),q=tau*(u*5+.093*sin(4*v));
  // The hem lags the sprung body. The upper rail and tie constrain
  // the hinge, so the folds move most at the bottom free edge.
  double free=pow(1.-v,1.93)*(1.-.935*gaussian((v-.383)/.093));
  double air=.007*sin(t*3.3+u*6.8+2.37*s)+.0037*cos(5.72*t-u*9.);
  double sway=free*(.303*sprung.brace+.195*sprung.roll+air);
  q+=.143*free*sin(2.745*t-3.02*v+6.4*u);
  double x=sway+mid-.759+(.307-.137*pinch+.031*(s>0))*u+.012*sin(4*v);
  return V{x,1.431+.724*v-.019*cos(q)*pow(1-v,5),
    s*(.57+.68*sway+.029*sin(q)*(1-.7*pinch)+.006*cos(2*q)+.009*sin(5*v))};
 };
 m.surface(46,17,s>0?0x816442:0x6c4a35,21,curtain,false);
 m.sweep(32,.011,0xab8757,21,[&](double u){return curtain(u,.383)+Z*(.006*s);},6);
 // Arched drip rail with a small crown over the centre of each light.
 for(int j:{0,1,2}){
  double a[]={-.799,-.286,.366,.798};
  auto rail=[&](double u){
   return V{mid+a[j]+(a[j+1]-a[j])*u,2.119+.049*sin(pi*u),s*(.634-.075*pow(abs(a[j]+(a[j+1]-a[j])*u)/.81,7))};
  };
  m.sweep(20,.032,trim,25,rail,9);
  m.sweep(20,.003,stripe,25,[&](double u){return rail(u)+Z*(.033*s);},5);
 }
 lamp(m,{-2.632,1.688,.744*s},s);
}
void passengerBody(Mesh&m,const ride::State& sprung,double t){
 mould(m,tub,shell,25,6,72);
 const Ring crown[]={{2.146,.842,.635,mid},{2.164,.909,.672,mid+.017},
   {2.181,.982,.708,mid+.047},{2.209,.992,.714,mid+.05},
   {2.243,.923,.687,mid+.021},{2.268,.854,.641,mid+.018},
   {2.293,.646,.531,mid+.006},{2.313,.311,.228,mid},{2.316,.088,.086,mid}};
 mould(m,crown,0x2a2520,24,5.3,72);
 const Ring rim[]={{1.374,.859,.635,mid},{1.388,.879,.654,mid},{1.42,.879,.654,mid},{1.433,.862,.639,mid}};
 mould(m,rim,trim,25,6,64);
 // Seat back squabs occupy each end of the enclosed compartment.
 for(int s:{-1,1}){
  double x=mid+s*.688;
  m.oval({x,1.431,0},{.177,.123,.571},0x60352a,24,24,9);
  m.oval({x+s*.056,1.644,0},{.088,.243,.514},0x543425,24,24,12);
  for(int j=-3;j<=3;j++)m.oval({x-.025*s,1.657,.132*j},{.011,.014,.014},0x412619,24,7,4);
  // Curved rear quarter and front backboard, with one clear opening.
  for(int p:{-1,1}){
   m.surface(14,10,0x30291f,25,[&](double u,double v){
    return V{mid+s*(.827+.05*v-.046*pow(u,5)),1.422+.757*v,p*(.268+.279*u)};
   },false);
  }
  m.box({mid+s*.841,1.565,0},{.04,.317,.584},trim,25);
  m.box({mid+s*.86,2.103,0},{.047,.137,.587},trim,25);
  door(m,s);canopy(m,s,sprung,t);
  m.sweep(48,.004,0x997246,25,[&](double u){return cove(mid-.812+1.624*u,1.352,s,.008);},6);
  // Step hangers, tread, boot-polished nose and punched tread bolts.
  for(double xx:{-3.547,-3.189}){
   m.sweep(16,.019,0x3c342b,5,[&](double u){return V{xx,.883-.399*u,s*(.493+.361*u-.057*sin(pi*u))};},8,X);
   m.rod({xx,.494,s*.887},{xx,.526,s*.887},.009,iron,5,7);
  }
  m.box({-3.363,.497,s*.846},{.55,.042,.173},0x3f3930,5);
  m.rod({-3.641,.511,s*.931},{-3.085,.511,s*.931},.012,0x785c3b,12);
  for(int j=0;j<13;j++)m.rod({-3.607+.039*j,.519,s*.782},{-3.607+.039*j,.519,s*.906},.004,0x63503e,5,6);
 }
}
void boxSeat(Mesh&m){
 // Recessed boot tapers onto front spring bolster and opens into a padded
 // driver's seat. Brass-rimmed welt and nail heads hold the leather cover.
 const Ring boot[]={{.817,.163,.409,-2.358},{.871,.218,.434,-2.312},
    {1.013,.301,.465,-2.262},{1.21,.341,.49,-2.185},{1.301,.364,.516,-2.162},
    {1.335,.354,.526,-2.154}};
 mould(m,boot,0x38291f,25,5.7);
 const Ring seat[]={{1.312,.353,.504,-2.154},{1.33,.369,.527,-2.154},
    {1.381,.381,.537,-2.154},{1.422,.354,.529,-2.154},{1.438,.308,.492,-2.154}};
 mould(m,seat,0x4a3025,24,4.8);
 for(int s:{-1,1}){
  m.sweep(16,.005,0x92693c,25,[&](double v){
   return V{-2.466+.588*v,1.365,s*(.541-.031*pow(abs(2*v-1),5))};
  },6);
  for(int j=0;j<10;j++)m.oval({-2.408+.052*j,1.342,s*.527},{.005,.005,.005},0x97673a,12,6,4);
  m.sweep(28,.026,0x382821,25,[&](double u){
   return V{-2.483+.701*u,1.267+.203*sin(pi*u)+.096*(1-u),s*(.517+.027*sin(pi*u))};
  },8);
  // Front kick-board and curved dash, hand grips relieved from the rails.
  m.sweep(18,.017,0x352b22,5,[&](double u){
   return V{-1.869+.657*u-.126*u*u,.984+.402*u*u,s*.482};
  },8);
  m.beam({-1.911,1.154,s*.433},{-1.761,.968,s*.469},.04,.046,iron,5);
 }
 m.box({-1.586,.982,0},{.498,.046,.969},trim,25);
 for(int j=-2;j<=2;j++)m.rod({-1.576+.072*j,1.005,-.417},{-1.576+.072*j,1.005,.417},.0045,0x5a4931,5,6);
 m.surface(26,11,0x432c21,24,[](double u,double v){
  double z=(2*u-1)*.481;
  return V{-1.361+.055*sin(v*pi)-.034*z*z+.004*sin(63*z)*sin(pi*v),.971+.411*v+.045*(1-4*z*z)*v,z};
 },false);
 m.sweep(18,.015,0x483622,25,[](double u){
  double z=(2*u-1)*.483;
  return V{-1.361-.034*z*z,1.382+.045*(1-4*z*z),z};
 },8,X);
}
void spring(Mesh&m,V low,V high,double s){
 // A pair of semi-elliptic, tapered packs. A parabolic leaf of fixed arc
 // length changes its eye spacing under the measured axle displacement.
 V centre=mix(low,high,.5);
 double rise=.5*(high-low).length();
 auto integral=[](double l,double y){
  y=max(1.e-6,2*y);
  return .5*(hypot(l,y)+l*l*asinh(y/l)/y);
 };
 double rest=integral(.4395,.157),span=.44;
 for(int j=0;j<4;j++){
  double delta=(integral(span,rise)-rest)/(.001+.999*span*asinh(max(.0001,2*rise)/span)/max(.0001,2*rise));
  span=clamp(span-delta,.352,.475);
 }
 V fore=(X-(high-low).unit()*(high-low).unit().x).unit();
 for(int k:{0,1}){
  V eye=k?high:low;
  for(int leaf=0;leaf<5;leaf++){
   double reach=1.-leaf*.156,depth=.00437-.00021*leaf;
   auto path=[&](double u){
    double a=(2*u-1)*reach;
    V p=mix(eye,centre,a*a)+fore*(span*a);
    return p+Y*((k?1:-1)*.00836*leaf);
   };
   int start=m.faces.size();
   m.surface(10,32,tint(0x423935,.82+.083*leaf),5,[&](double a,double u){
    V along=(path(u+.001)-path(u-.001)).unit(),normal=Z.cross(along);
    double relief=.0014*pow(abs(2*u-1),6),q=tau*a;
    return path(u)+normal*((depth-relief)*tack08::arc(sin(q)))+Z*((.027-.0014*leaf)*tack08::arc(cos(q)));
   },true,true);
   for(int i=0;i<32;i++)for(int j:{0,4}){
    int f=start+2*(10*i+j);
    wheelwright::mark(m,f,tint(0x706457,.67+.27*rand01(1917+i+leaf*83+j)));
   }
  }
  m.box(eye,{.115,.081,.077},0x352e28,5);
  for(double u:{-.043,.043}){
   V p=eye+fore*u;
   for(double d:{-.031,.031}){
    m.rod(p+V{0,-.057,d},p+V{0,.057,d},.0068,iron,5,10);
    m.rod(p+V{0,.041,d},p+V{0,.053,d},.012,0x624432,5,6);
   }
   m.rod(p+V{0,-.049,-.031},p+V{0,-.049,.031},.0068,0x42352b,5,11);
  }
  for(double w:{.29,-.29}){
   V p=mix(eye,centre,w*w)+fore*(span*w)+Y*((k?1:-1)*.013);
   for(int side:{-1,1})m.box(p+Z*(.029*side),{.018,.051,.0074},0x513c2d,5);
   m.rod(p+Z*.037,p-Z*.037,.0053,0x674d39,5,9);
  }
  V pin=centre+fore*((k?1:-1)*span);
  tack08::loop(m,pin,fore*.018,Y*.018,.00531,0xa58259,28);
  m.rod(pin-Z*.042,pin+Z*.042,.017,0x433830,5,16);
  m.rod(pin-Z*.051,pin+Z*.051,.009,0x8c6c48,12,8);
  for(int side:{-1,1})m.rod(pin+Z*(side*.042),pin+Z*(side*.047),.014,0x4b3b2b,5,6);
 }
}
}
