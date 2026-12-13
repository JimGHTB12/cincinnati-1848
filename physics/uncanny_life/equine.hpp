#pragma once
// Frozen bridle and muzzle details by module, sha256 53107db3ae13911ea7f5ac2845b9dd4b2104801c7b1adec454238e465ca153e8
#include "../hero_sculpt_v2/horse_detail.hpp"
// module Poll::skin, bridle, gait-space tail and fetlock passes retained.
// Kept local to avoid modifying the original distance model. Include after
// hero.hpp and uncanny_life/portrait.hpp in living_city/horse.hpp.
namespace life28 {
using hero::field;
using hero::coat;
using hero::blendDye;
using hero::lockHair;
// Retain the skeletal deformation and rest-space pigment of seats 08/16.
// Comb short, low-contrast undercoat and modulate muscle relief with load.
// Separate passive shape from muscle recruitment. The near forefoot lift
// changes loading even when carriage speed and gait oscillator are zero.
struct Tension {
 double scapula,triceps,glute,flexor,tendon,barrel,vessel,lower;
 explicit Tension(V p){
  double x=p.x,y=p.y,z=abs(p.z);
  double side=smooth((z-.069)/.114);
  double d=x-.514+.33*(y-1.25);
  scapula=side*(.022*bump(d/.127,(y-1.281)/.236)
               -.009*bump((d+.131)/.058,(y-1.263)/.178));
  triceps=side*(.017*bump((x-.48-.39*(y-1.049))/.102,(y-1.083)/.155)
              -.009*bump((x-.34-.23*(y-1.049))/.064,(y-1.103)/.202));
  glute=side*(.018*bump((x+.698+.266*(y-1.28))/.149,(y-1.295)/.242)
            -.009*bump((x+.56+.35*(y-1.193))/.043,(y-1.137)/.152));
  barrel=bump((x+.143)/.362,(y-1.153)/.29);
  double u=x-(x>0?.65:-.68);
  double gate=smooth((y-.122)/.131)*smooth((z-.086)/.041);
  flexor=gate*(.0091*bump((u+(x>0?.109:.034))/.068,(y-.786)/.151)
             -.0047*bump((u+(x>0?.184:.108))/.027,(y-.718)/.123));
  // Joint capsules, the palmar flexor and a parallel shallow channel.
  double knee=x>0?.596:-.769;
  double h=x>0?.548:.575;
  tendon=gate*gaussian((y-.414)/.169)*(.0047*gaussian((u+.084)/.019)-.0031*gaussian((u+.059)/.014));
  lower=gate*(.0107*bump((x-knee)/.116,(y-h)/.075)
            +.0074*bump((x-knee-.012)/.096,(y-h+.038)/.119)
            +.0041*bump((u+.055)/.071,(y-.219)/.055)
            +.0031*bump((x-knee)/.09,(y-.359)/.107));
  vessel=side*(.0035*bump((y-1.016+.036*sin(9*x))/.018,(x-.155)/.342)
             +.0026*bump((x-.617-.38*(y-1.39)-.012*sin(42*y))/.015,(y-1.39)/.174));
 }
};
struct Recruitment {
 double compress,protract,bend,weight;
 Recruitment(const hide::Limb &p,V body,int i){
  auto rest=hide::rest(i<2,i%2?1:-1);
  double step=(p.elbow.x-rest.elbow.x-body.x)/(i<2?.235:.18);
  double fold=(p.knee.x-rest.knee.x)-(p.fetlock.x-rest.fetlock.x)*.64;
  double height=p.hoof.y-body.y;
  double paw=smooth((height-.042)/.194);
  compress=sat((.216+p.hoof.y-p.fetlock.y)/.028);
  protract=clamp(step+.61*paw,-1.,1.);
  bend=sat(abs(fold)/.135+.27*paw);
  weight=sat(.39+.61*compress-.42*paw);
 }
 double offset(const Tension&w,double breath)const{
  return breath*w.barrel+w.scapula*(.73*protract+.57*bend)
        +w.triceps*(.77*weight-.46*protract)+w.glute*(.72*weight-.81*protract)
        +w.flexor*(.29+.71*bend)+w.tendon*(.73+.55*weight)
        +w.lower*(.89+.19*bend)+w.vessel*(.83+.19*weight);
 }
};
inline bool horse(Mesh&m,V body,const Basis& neck,const hide::Limb* pose,C,int id,double t,double theta,double speed){
 static const hide::Rig& rig=hide::rig();
 static const hero::Pelt pelt(rig);
 size_t start=m.verts.size(),first=m.faces.size();
 hide::draw(m,body,neck,pose,coat(id),id);
 double breath=.0069*sin(2.38*t+id+.33*sin(.87*t));
 static const auto muscles=[](){
  vector<Tension> r;r.reserve(rig.weights.size());
  for(auto &w:rig.weights)r.emplace_back(w.x);
  return r;
 }();
 Recruitment load[4]={{pose[0],body,0},{pose[1],body,1},{pose[2],body,2},{pose[3],body,3}};
 for(size_t i=0;i<rig.weights.size();i++){
  const hide::SkinPoint &w=rig.weights[i];
  double lift=load[w.leg].offset(muscles[i],breath);
  if(id==2&&m.binding())m.rest(start+i,28.+w.x.x,w.x.y);
  m.verts[start+i]=V(m.verts[start+i])+m.root.vec(pelt.normal[i])*(pelt.relief[i]+lift);
 }
 for(size_t j=0;j<rig.faces.size();j++){
  C c=pelt.colors[j][id];
  m.colors[first+j]=packed(c);m.kinds[first+j]=23;
  if(j%4)continue;
  Face f=rig.faces[j];
  V p=rig.weights[f.a].x;
  V a=m.verts[start+f.a],b=m.verts[start+f.b],d=m.verts[start+f.c];
  V normal=(b-a).cross(d-a).unit();
  double u=rand01(j+37),v=(1-u)*rand01(j+313);
  V root=a+(b-a)*u+(d-a)*v;
  double w=bump((p.x+.395)/.17,(p.y-1.27)/.14);
  V comb=m.root.vec({-smooth((p.y-.62)/.53)+w*8*(p.y-1.27),
       -.36-.84*(1-smooth((p.y-.61)/.59))-w*8*(p.x+.395),.27*sin(p.z*6)});
  V across=normal.cross(comb).unit(),along=across.cross(normal);
  V tip=root+along*(.0026+.0037*u)+normal*(.00047+.00061*v);
  V edge=across*(.00019+.00021*v);
  int k=m.verts.size();
  m.verts.emplace_back(root-edge-normal*.00012);
  m.verts.emplace_back(root+edge-normal*.00012);
  m.verts.emplace_back(tip);
  m.tri(k,k+2,k+1,tint(c,.957+.133*rand01(j+94)),23);
 }
 return true;
}
struct Poll28 : hero::Poll {
 // The neck and head are skinned in different frames. Solve the outside
 // of their union in the local poll frame before laying out the cheekpiece.
 Basis intoNeck;
 Poll28(int i,double time,const Basis& neck,const Basis& head):hero::Poll{i,time}{
  auto project=[&](V v){return V{v.dot(neck.i),v.dot(neck.j),v.dot(neck.k)};};
  intoNeck={hide::baseNeck+project(head.o-neck.o),project(head.i),project(head.j),project(head.k)};
 }
 double clearance(V p)const{
  V d=intoNeck(p);d.z=abs(d.z);
  double a=hide::ell(d,{.786,1.532,0},{.229,.547,.181},-.594);
  a=hide::blend(a,hide::ell(d,{.895,1.79,0},{.185,.283,.133},-.75),.064);
  return hide::blend(a,hide::ell(d,{.681,1.675,0},{.109,.346,.119},-.78),.055);
 }
 V seat(V p,V out)const{
  if(clearance(p)>=.003)return p;
  double lo=0,hi=.18;
  for(int i=0;i<13;i++){
   double u=(lo+hi)*.5;
   if(clearance(p+out*u)<.003)lo=u;else hi=u;
  }
  return p+out*hi;
 }
 V side(double x,double y,int s)const{
  double lo=.01,hi=3.13;
  for(int i=0;i<13;i++){
   double a=(lo+hi)*.5;
   if(skin(a,y).x>x)lo=a;else hi=a;
  }
  return seat(V{x,y,s*(skin((lo+hi)*.5,y).z+.004)},Z*s);
 }
 V brow(double u)const{
  double k=2*u-1,a=k*1.651;
  V outward{cos(a),0,sin(a)};
  V p=skin(a,.062+.016*k*k+.004*cos(4*k)) +outward*.0054;
  return seat(p,outward);
 }
 V cap(double u)const{
  double a=pi*(u-.5);
  int s=a<0?-1:1;
  V anchor=brow(s<0?0:1);
  V p{anchor.x-.032*cos(a),anchor.y+.099*cos(a),abs(anchor.z)*sin(a)};
  return seat(p,{0,cos(a),sin(a)});
 }
 template<class F,class G>void band(Mesh&m,F curve,G outward,int count,double width,C leather)const{
  auto point=[&](double u,double x,double y){
   V tangent=(curve(sat(u+.001))-curve(sat(u-.001))).unit();
   V across=tangent.cross(outward(u)).unit();
   V outer=across.cross(tangent);
   double wrinkle=.00047*sin(41*u+.3)+.00039*sin(71*u-.4);
   return curve(u)+across*(width*x)+outer*(y+wrinkle);
  };
  // Rounded fold at either slit edge of the two-layer strap.
  m.surface(8,count,leather,24,[&](double u,double v){
   double a=tau*u+pi/8.;
   return point(v,copysign(abs(cos(a))>.66?.5:.413,cos(a)),copysign(abs(sin(a))>.66?.0032:.0024,sin(a)));
  });
  for(int i=0;i<count;i++)for(int side:{-1,1}){
   double a=(i+.14)/count,b=(i+.76)/count;
   m.patch(point(a,.361*side-.024,.00384),point(a,.361*side+.024,.00384),
           point(b,.361*side+.019,.00384),point(b,.361*side-.029,.00384),
           tint(0xa38764,.81+.24*rand01(i+113*side)),22);
  }
 }

 // A nostril changes its aperture and alar curvature with the breath.
 // The bit and cheek stay fixed while the relaxed lower lip yields.
 double breathe()const{
  double cycle=2.024*t+.741*id+.37*sin(.81*t+2.7*id);
  double draw=gestures::cue(t,id==2?54.82:42.702+.167*id,id==2?55.89:43.61+.19*id,.365,.48);
  return .66*sin(cycle)+.71*draw;
 }
 double workJaw()const{
  double a=id==2?55.626:42.69+.42*id;
  return gestures::cue(t,a,a+.58,.147,.321)+.44*gestures::cue(t,a+.527,a+.938,.192,.147);
 }
 double nostril(double az,double y)const{
  double breath=breathe();
  double b=(y+.397+.0028*breath)/(.029+.0044*breath);
  double c=(az-.825-.124*b+.08*b*b)/(.245+.033*breath+.057*tanh(b));
  return sqrt(b*b+c*c);
 }
 double lipLine(double az)const{
  return -.472+.031*smooth((az-.271)/1.43)-.0043*workJaw()*gaussian(az/.83)
      +.0088*gaussian((az-1.592)/.194)+.0011*sin(7.2*az+.36*id)*gaussian((az-.87)/.78);
 }
 V skin(double a,double y)const{
  V point=hero::Poll::skin(a,y);
  double q=acos(clamp(cos(a),-1.,1.));
  double vessel=.0022*bump((q-1.294-1.03*(y+.14)-.022*sin(90*y))/.047,(y+.139)/.089)
       +.00154*bump((q-1.18+1.64*(y+.21)-.028*cos(73*y))/.039,(y+.195)/.063);
  double pulse=.0028*breathe()*gaussian((y+.422)/.042);
  double jaw=workJaw(),mouth=lipLine(q);
  double baseA=hero::Poll::nostril(q,y),n=nostril(q,y);
  auto aperture=[](double b){return .011*gaussian((b-1.12)/.34)-.034*gaussian(b/.84);};
  // Softer alar rim, the dorsolateral wing and shallow furrow where
  // it turns into the cheek. A deforming soft palate floors the recess.
  double wing=sin(2.9*q+.08*id),flare=.0014*breathe();
  double depth=.040+.0026*wing+flare;
  double hollow=-depth*gaussian(n/.798)-.0041*gaussian(n/.493);
  double edge=(.0092+flare+.0018*wing)*gaussian((n-1.116)/.377);
  double alar=-.00292*gaussian((n-1.64)/.28)*smooth((q-.65)/.42);
  pulse+=edge+hollow+alar-aperture(baseA);
  // A shallow commissure yields at the pin. Carry the mobile crease on
  // the actual lip surface rather than superpose a second dark stroke.
  double bite=bump((q-1.591)/.318,(y+.433)/.029);
  double old=.009*gaussian((y+.472-.031*smooth((q-.271)/1.43))/.006)*smooth((2.23-q)/.46);
  pulse+=old+.0112*bite-.0068*gaussian((y-mouth)/.0058)*smooth((2.21-q)/.51);
  pulse+=.00057*gaussian((y+.433)/.067)*sin(29*q+127*y+id)*sin(11*q-243*y);
  pulse+=.00071*gaussian((n-1.37)/.581)*sin(17*q+89*y+.57*id);
  double lip=gaussian((y-mouth+.011)/.012)*smooth((2.16-q)/.79);
  pulse+=.0047*lip-.0037*gaussian((y-mouth)/.005)*smooth((2.06-q)/.54);
  double lower=smooth((mouth-y+.006)/.027)*smooth((2.18-q)/1.14);
  point=point+V{-.0028*jaw,-.0076*jaw,.0041*jaw*sin(t*7.1+id)}*lower;
  point=point+V{.0051*jaw*lip,0,0};
  // Build both orbital pads into the continuous skull. The lower lid
  // rolls into an infraorbital hollow on the same surface as the cheek.
  double u=(q-1.026)/.239,h=(y+.021-.019*(q-1.026))/.032;
  double brow=.0071*bump(u*.86,h-.42)-.0038*bump(u+.21,h+1.42)
             +.0029*bump(u+.95,h+.55)-.00196*bump(u-.92,h-.53);
  return point+V{cos(a),0,sin(a)}*(vessel+pulse+brow);
 }
 void draw(Mesh&m)const{
  size_t faceBase=m.faces.size(),vertexBase=m.verts.size();
  constexpr int n=204,rows=199;
  C fur=coat(id);
  int start=m.faces.size();
  // Solve once for equal increments of a continuous integral density,
  // retaining the full 360-degree chart. The mobile alar fold, palate
  // and commissure are now sampled at roughly one millimetre.
  struct Samples{
   array<double,2*n+1> az;
   array<double,2*rows+1> y;
   Samples(){
    auto invert=[](auto& table,double lo,double hi,auto curve){
     for(size_t i=0;i<table.size();i++){
      double target=curve(lo)+(curve(hi)-curve(lo))*i/(table.size()-1);
      double a=lo,b=hi;
      for(int j=0;j<46;j++){double c=.5*(a+b);if(curve(c)<target)a=c;else b=c;}
      table[i]=(a+b)*.5;
     }
     table[0]=lo;table.back()=hi;
    };
    invert(az,0.,tau,[](double q){
     auto f=[](double a){return a+1.047*erf((a-.886)/.435)+.319*erf((a-1.058)/.226);};
     return q<pi?f(q):2*f(pi)-f(tau-q);
    });
    invert(y,-.51,.172,[](double u){
     return u+.228*erf((u+.404)/.053)+.105*erf((u+.461)/.028)+.119*erf((u+.022)/.037);
    });
   }
  };
  static const Samples knots;
  auto angle=[](double u){return knots.az[lround(u*2*n)];};
  auto height=[](double v){return knots.y[lround(v*2*rows)];};
  m.surface(n,rows,fur,23,[&](double u,double v){return skin(angle(u),height(v));},true,true);
  m.seam(vertexBase,n+1,rows+1);
  if(m.binding())for(int j=0;j<=rows;j++)for(int i=0;i<=n;i++)
   m.rest(vertexBase+j*(n+1)+i,8.+.13*angle(double(i)/n),height(double(j)/rows));
  for(int j=0;j<rows;j++)for(int i=0;i<n;i++){
   double a=angle((i+.5)/n),y=height((j+.5)/rows);
   double b=acos(cos(a));
   V p=skin(a,y);
   double noise=field(p*77,id);
   C c=tint(fur,.88+.112*noise+.115*cos(a)+.072*field(p*19,id));
   c=blendDye(c,0x443733,smooth((-.312-y+.058*(noise-.5))/.152));
   double cavity=nostril(b,y);
   c=blendDye(c,0x171313,smooth((1.075-cavity)/.491));
   double crease=smooth((.0043-abs(y-lipLine(b)))/.0037)*smooth((2.127-b)/.364);
   c=blendDye(c,0x271c1a,crease*.86);
   double mottle=.052*(field(p*267,id+31)-.5)+.043*(field(p*136,id+119)-.5);
   c=tint(c,1.+mottle*gaussian((y+.427)/.058));
   if(id==1||id==3){
    double width=.008+.017*gaussian((y+.01)/.061)+.004*sin(42*y)+.008*noise;
    c=blendDye(c,0xcabda5,smooth((width-abs(p.z+.006*sin(27*y)))/.009)*smooth((.08-y)/.04)*smooth((y+.337)/.061)*smooth(cos(a)));
   }
   RGB col{uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
   m.colors[start+2*(i+n*j)]=m.colors[start+2*(i+n*j)+1]=col;
  }
  for(int s:{-1,1}){
   V out=Z*s;
   int fold=m.verts.size();
   m.surface(143,8,0x302120,23,[&](double u,double v){
    double a=.012+1.998*u;
    double w=(.00189+.00157*workJaw())*(.439+.561*pow(sin(pi*u),.61));
    double h=lipLine(a)+w*(v-.5)*2.;
    return skin(a*s,h)+V{cos(a),0,s*sin(a)}*(.00065-.00189*pow(2*v-1,2));
   },false);
   if(m.binding())for(int j=0;j<=8;j++)for(int i=0;i<=143;i++){
    double a=.012+1.998*i/143.;
    m.rest(fold+j*144+i,8.+.13*(s>0?a:tau-a),lipLine(a)+.0045*(j/8.-.5));
   }
   // Orbital margins follow the actual azimuth of the skull on both sides.
   // Hide the transition by sinking the outermost arc into the cheek.
   double snap=id==2?55.087:id==1?43.45:id==0?42.978:35.32;
   double blink=gaussian((t-snap-.007*s)/.049);
   double randomBlink=pow(max(0.,cos(1.49*t+id+.57*sin(.91*t))),306.);
   const double openness=1.-.951*max(blink,randomBlink);
   auto orbital=[&](double u,double v,double skirt=0.){
    double k=2*u-1,w=pow(max(.012,1-k*k),.673);
    double az=1.026-k*(.172+.09*skirt),sinA=sin(az)*s,cosA=cos(az);
    V radial=V{.68*cosA,0,sinA}.unit();
    double y=-.022-.0042*k+w*(-.012+.029*openness*v+.0029*k)
             +.00063*(v-.5)+(.014+.008*w)*(2*v-1)*skirt;
    double canthus=smooth((1-abs(k))/.244);
    double bulge=(.00077+.00497*w+.0064*w*openness*sin(pi*v))*(.31+.69*canthus);
    double sink=(.00049+.00114*(1-canthus))*skirt;
    double crease=.00044*sin(2*pi*skirt)-.00049*gaussian((skirt-.241)/.107);
    return skin(s*az,y)+radial*(bulge*pow(1-skirt,2.61)+crease*canthus-sink*skirt-.00019*(1-canthus));
   };
   constexpr int columns=46,rowsEye=24;
   int offset=m.verts.size(),startEye=m.faces.size();
   m.surface(columns,rowsEye,0x241811,14,[&](double u,double v){return orbital(u,v);},false);
   if(m.binding())for(int j=0;j<=rowsEye;j++)for(int i=0;i<=columns;i++)
    m.rest(offset+j*(columns+1)+i,14.+i*.056/columns,j*.027/rowsEye);
   for(int j=0;j<rowsEye;j++)for(int i=0;i<columns;i++){
    double u=(i+.5)/columns,v=(j+.5)/rowsEye;
    double x=2*u-1,y=(v-.5)*openness+.19*(openness-1);
    double r=hypot(x*1.32,y*1.57);
    double dark=smooth((hypot(x*1.61,y*5.12)-.75)/.18);
    C iris=hero::blendDye(0x090909,0x50301c,dark*.91);
    iris=hero::blendDye(iris,0x171210,smooth((r-.82)/.19));
    int k=startEye+2*(i+j*columns);
    m.colors[k]=m.colors[k+1]=packed(tint(iris,.79+.23*rand01(i*41+j)));
   }
   for(int d:{0,1}){
    auto margin=[&](double u){return orbital(u,d);};
    m.sweep(32,d?.00147:.0011,0x251b18,23,margin,6,Y,.82);
    // The lower meniscus shares the chart of the cornea, so the film is
    // reflective even when the material of the surrounding coat is matte.
    if(!d){
     int wet=m.verts.size();
     m.sweep(36,.00063,0x352523,14,[&](double u){
      return orbital(u,.059)+V{.0004,0,.00052*s};
     },6,Y,.56);
     if(m.binding())for(int i=wet;i<int(m.verts.size());i++)
      m.rest(i,14.+((i-wet)/6)*.056/36.,.0014+.00065*((i-wet)%6));
    }
    int lids=m.faces.size(),lidBase=m.verts.size();
    m.surface(32,11,tint(fur,.917),23,[&](double u,double v){
     return orbital(u,d,v);
    },false);
    for(int j=0;j<=11;j++)for(int i=0;i<=32;i++){
     double u=i/32.,v=j/11.;
     V p=orbital(u,d,v);
     double az=atan2(p.z,p.x);
     if(m.binding())m.rest(lidBase+33*j+i,8.+.13*(s<0?tau+az:az),p.y);
     if(i==32||j==11)continue;
     C pigment=tint(fur,.88+.112*field(p*77,id)+.115*cos(az)+.072*field(p*19,id));
     C c=blendDye(pigment,0x37261f,.513*gaussian(v/.39));
     int k=lids+2*(j*32+i);m.colors[k]=m.colors[k+1]=packed(c);
    }
    for(int j=0;j<(d?35:17);j++){
     double u=(j+.27+.55*rand01(j+51))/(d?35.:17.);
     V p=margin(u);double length=(d?1.:.392)*(.004+.007*rand01(j+95));
     filament(m,4,.000233,0x261e18,[&](double v){
      return p+V{.42,.21*(d?1:-1),.9*s}*(v*length)+Y*(.0023*v*v);
     },X,23);
    }
   }
   // An ear shell with a forward-facing concavity, thick rolled rim and
   // differently timed pinna rotations. The base enters the poll.
   {
    double timing=t*(1.81+.39*s)+id+1.83*s;
    double alert=gestures::cue(t,id==2?54.71:41.78,id==2?56.41:43.71,.186,.619);
    timing+=1.62*alert*s;
    double hear=id==2?55.274:42.95+.163*id;
    double flick=gestures::cue(t,hear+.082*s,hear+.53+.053*s,.083,.319);
    double pin=gestures::cue(t,hear+.187,hear+.88,.191,.334);
    auto place=m.local(pitch(-.204+.173*sin(timing)+(.342-.12*s)*flick-.127*pin,{-.007,.112,s*.063})*yaw(s*(.328+.63*pow(.5+.5*sin(timing*1.7),5)+.751*flick-.388*pin)));
    auto ear=[&](double u,double v){
     double a=tau*u,r=.012*(1-v)+.032*pow(sin(pi*(.127+.863*v)),.78);
     double x=(.014+.014*rand01(id+71))*v-.011*pow(v,3)+.81*r*cos(a)-.043*pow(max(0.,cos(a)),3)*sin(pi*v);
     return V{x,(.155+.029*rand01(id*19+91))*v,r*sin(a)+.039*v*s};
    };
    m.surface(32,24,tint(fur,1.076),23,ear,true,true);
    for(int j=0;j<65;j++){
     double q=rand01(919+j),w=rand01(j+962);
     double a=.188*(q-.5),b=.119+.652*w;
     V start=ear(a,b)+X*.0014;
     filament(m,4,.00023+.00029*w,tint(fur,1.21+.39*q),[&](double v){
      return start+V{.005*sin(v*2.2),(.005+.015*q)*v,-.022*a*v};
     },Z,23);
    }
    m.surface(13,16,tint(fur,.58),23,[&](double u,double v){
     return ear(.223*(u-.5)*sqrt(sin(pi*(.03+.94*v))),.136+.778*v)+X*.00091;
    },false);
   }
   sculpt31::vibrissae(m,*this,s);
   V anchor=brow(s<0?0:1);
   array<V,9> path={anchor,side(-.044,.035,s),side(-.048,-.028,s),
       side(-.036,-.098,s),side(.009,-.168,s),side(.033,-.238,s),
       side(.051,-.317,s),side(.05,-.352,s),V{.055,-.365,.123*s}};
   auto cheek=[&](double u){
    V b=saddler::through(path,u);
    V fit=side(b.x,b.y,s);
    double r=max(0.,s*(fit.z-b.z));
    return b+out*(r+.0016*(1.-u)*sin(pi*u));
   };
   saddler::strap(m,cheek,.0284,out,44,.0063,false);
   sculpt31::edgework(m,cheek,s);
   saddler::buckle(m,cheek(.539),cheek(.57)-cheek(.512),s,.0309);
   // Small leather keeper holds the folded tail below the buckle.
   V keeper=cheek(.635)+out*.005;
   auto cross=out.cross(cheek(.65)-cheek(.62)).unit();
   m.beam(keeper-cross*.017,keeper+cross*.017,.008,.012,0x332116,24);
   // The pivot, open cheek plate and swivel are drawn with the working rein.
   // Bridle rosette and concentric rolled rim meet all three straps.
   m.rod(anchor-out*.003,anchor+out*.012,.0182,0x513721,24,22);
   m.oval(anchor+out*.012,{.0157,.0157,.0054},0x997044,12,25,9);
   m.sweep(32,.0012,0xb69358,12,[&](double u){
    return anchor+out*.015+V{.0126*cos(tau*u),.0126*sin(tau*u),0};
   },6,Z);
   m.oval(anchor+out*.017,{.0058,.0058,.0017},0x875f33,12,14,6);
  }
  band(m,[&](double u){return brow(u);},[](double u){
    double a=(2*u-1)*1.651;return V{cos(a),0,sin(a)};
   },65,.028,0x3b281e);
  band(m,[&](double u){return cap(u);},[](double u){
    double a=pi*(u-.5);return V{0,cos(a),sin(a)};
   },51,.034,0x39251b);
  band(m,[&](double u){double a=tau*u;return skin(a,-.325+.008*cos(a))+V{.005*cos(a),0,.005*sin(a)};},
   [](double u){return V{cos(tau*u),0,sin(tau*u)};},76,.031,0x3f2b21);
  if(m.binding()){
   // Metric, oblique projection in the poll frame. Mark moving fittings
   // only. A bit, cheek buckle or rosette can rotate but cannot swim.
   vector<uint8_t> fitted(m.verts.size()-vertexBase);
   for(size_t j=faceBase;j<m.faces.size();j++){
    if(m.kinds[j]!=12)continue;
    Face f=m.faces[j];
    for(int i:{f.a,f.b,f.c}){
     if(fitted[i-vertexBase])continue;
     fitted[i-vertexBase]=1;
     V d=V(m.verts[i])-m.root.o;
     double z=d.dot(m.root.k)/m.root.k.dot(m.root.k);
     double x=d.dot(m.root.i)/m.root.i.dot(m.root.i);
     double y=d.dot(m.root.j)/m.root.j.dot(m.root.j);
     m.rest(i,20.+.948*x+.317*z,.966*y-.253*z+.09*x);
    }
   }
  }
 }
};
// Precompute the outer edge of the actual continuous rest hide. A quadratic
// section coordinate resolves the round crest without a square-root kink.
// This is geometry, not a texture. The table is built once from the SDF.
struct Crest {
 static constexpr int nx=96,ny=44;
 array<double,nx+1> height;
 array<array<double,ny+1>,nx+1> widths;
 static constexpr double x0=.255,x1=1.015;
 Crest(){
  for(int i=0;i<=nx;i++){
   double x=x0+(x1-x0)*i/nx;
   double lo=2.125,hi=lo;
   while(lo>1.21&&hide::sculpt({x,lo,0})>0){hi=lo;lo-=.018;}
   for(int j=0;j<16;j++){
    double y=.5*(lo+hi);
    if(hide::sculpt({x,y,0})>0)hi=y;else lo=y;
   }
   height[i]=lo;
   for(int j=0;j<=ny;j++){
    double y=height[i]-.402*pow(j/double(ny),2);
    lo=0;hi=.412;
    for(int l=0;l<14;l++){
     double z=.5*(lo+hi);
     if(hide::sculpt({x,y,z})>0)hi=z;else lo=z;
    }
    widths[i][j]=lo;
   }
  }
 }
 V surface(double x,double h,int side)const{
  double iF=sat((x-x0)/(x1-x0))*nx,jF=sqrt(sat(h/.402))*ny;
  int i=min(nx-1,int(iF)),j=min(ny-1,int(jF));
  auto at=[&](int k){
   double w=widths[k][j]+(jF-j)*(widths[k][j+1]-widths[k][j]);
   return V{x,height[k]-h,w*side};
  };
  return mix(at(i),at(i+1),iF-i);
 }
};
inline void mane(Mesh&m,V body,const Basis& neck,int id,double t,double step,double speed,C hair){
 static const Crest crest;
 int right=id%2?-1:1;
 // Secondary locks lie on the reverse side; their tips do not cross the
 // mid-plane. Gust and stride travel down each guide with a phase delay.
 for(int j=0;j<98;j++){
  double f=(j+.23+.53*rand01(832+j))/98.;
  double curl=rand01(311+j),lf=rand01(57+j),seed=tau*rand01(8931+j);
  int side=rand01(j+666)<.292?-right:right;
  double drop=(.143+.105*lf+.033*sin(17*f+id))*(side==right?1.:.84);
  double influence=gaussian((f-.25)/.111);
  auto path=[&](double u,double spread,double length){
   double w=u*length;
   double ripple=sin(11*w+7*f+2*curl+.4*spread);
   double wind=.01*sin(4*t+8*f-3.8*w)+.011*speed*sin(step-2.8*w);
   double x=.433+.533*f+.0058*spread-.031*w-.046*w*w+.011*w*ripple;
   double h=drop*w*w;
   V p=crest.surface(x,h,side);
   double fly=sin(pi*u);
   double coat=.009+.012*curl+.008*spread+.0038*sin(19*w+seed);
   p.z+=side*(coat*(.53+.48*fly)*smooth(u/.23)+u*wind
     +.012*w*sin(5*w+seed)+influence*.033*smooth(u/.31));
   p.y+=.017*fly+.006*curl*sin(2*pi*u)+.008*w*ripple-.0059*(1-smooth(u/.15));
   // Use the same shoulder-to-neck blending as the skin itself.
   double weight=smooth((p.y+.45*p.x-1.513)/.693)*smooth((p.x-.268)/.377);
   V anchor=mix(p+body,neck(p-hide::baseNeck),weight);
   return anchor+V{wind*u,.52*wind*u*u-.021*u*u,side*wind*u*u};
  };
  C dye=tint(hair,.73+.55*curl);
  m.sweep(13,.0063+.0031*lf,dye,23,[&](double u){return path(u,0,.81);},5,X,.08);
  for(int strand=0;strand<10;strand++){
   int k=j*10+strand;
   double b=rand01(k+774)*2-1,r=rand01(k+451);
   double length=.62+.51*r+.083*b;
   auto strandPath=[&](double u){
    V p=path(u,b,length);
    double z=.0057*u*sin(7*u+seed+4*b);
    return p+V{b*.0034*u,z*.719,z*side};
   };
   lockHair(m,strandPath,15,strand<4?.0022:.00052+.00033*r,
         tint(dye,.81+.51*r+.16*b),seed+4*b);
  }
 }
}
inline void finishHorse(Mesh&m,V body,const Basis& neck,const Basis& headFrame,const hide::Limb* pose,int id,double t,double theta,double speed){
 C hair=id==2?0x564c42:0x241b17;
#ifndef LIVING_CITY_GROOM
 double seed=id*2.391;
 for(int j=0;j<466;j++){
  double a=rand01(j+380)*tau,r=sqrt(rand01(j+991)),len=.974+.328*rand01(j+89);
  double wave=rand01(j+416);
  auto strand=[&](double u){
   double v=u*len/1.27;
   double phase=2.17*t+seed-3.38*v;
   double flick=.261*pow(.5+.5*sin(.85*t+seed),6)*sin(phase);
   double turn=a+.26*sin(8*v+seed)+.163*sin(12*v+a);
   double spread=.061+.034*v+.032*wave*v*v+.021*sin(4*v);
   return body+V{-.892-.242*(1-exp(-7*v))-.067*v*sin(phase)-.13*abs(flick)+r*spread*cos(turn),
        1.49-1.27*pow(v,1.073)+.18*v*abs(flick)+.014*v*sin(turn*3),
        r*spread*sin(turn)+v*(.102*sin(phase)+flick+.055*speed*sin(theta-2.8*v))};
  };
  C dye=tint(hair,.67+.76*wave);
  if(j<26)m.sweep(19,.016,dye,23,strand,5,Z,.06);
  else lockHair(m,strand,22,j<213?.0056:.00142,dye,a);
 }
#endif
 // Round cubic mane via fifty::hair50.
 {
  auto place=m.local(headFrame);
  Poll28 poll{id,t,neck,headFrame};poll.draw(m);
  for(int j=0;j<227;j++){
   double q=rand01(j+223),r=rand01(j+811),s=.078*(q-.5);
   auto forelock=[&](double u){
    double y=.15-(.148+.084*r)*u;
    V p=poll.skin((s+.022*u*sin(4*u+3*q+t*1.7)+.032*u)/.108,y);
    return p+V{.003+.013*sin(pi*u)+.009*r,.013*sin(pi*u),0};
   };
   lockHair(m,forelock,13,.0007+.00141*q,tint(hair,.79+.62*r),q*tau);
  }
 }
 for(int i=0;i<4;i++){
  auto limb=pose[i];
  V heel=limb.hoof;
#ifndef LIVING_CITY_FETLOCK
  V ankle=limb.fetlock;
  for(int j=0;j<49;j++){
   double a=pi+.91*sin(2.18*(j/7))+.16*(rand01(j+61)-.5),r=rand01(j+339);
   V out=X*cos(a)+Z*sin(a);
   auto fringe=[&](double v){
    return mix(ankle,heel,(.216+.139*r)*v)+out*(.038+.018*sin(pi*v)+.017*r*v)+V{-.027*v*v,.011-.006*r*v,.006*sin(2.7*v+j/7.+theta)*v};
   };
   lockHair(m,fringe,7,j%7?.00163:.0049,tint(id==2?0x958675:0x4a3629,.79+.49*r),a);
  }
#endif
  // Sediment ejecta in the planted hoof frame. The projectile phase is
  // distance driven, matching the gait contract. No emission at rest.
  double phase=fract(theta/tau+.5*(i%2)+(i>=2?.25:0.));
  for(int j=0;j<17;j++){
   double dt=phase*1.32,b=rand01(57*i+j),u=rand01(608+j),a=tau*rand01(83*j+i);
   double y=dt*(.49+.83*b-4.905*dt);
   double size=(.002+.006*u)*speed*smooth(y/.022);
   bool dormant=id==2||size<.0005; if(dormant)size=.00065;
   V p=heel+V{(.088+dt*.56*b)*cos(a)-.211*dt,y,(.071+dt*.52*u)*sin(a)};
   if(dormant)p=heel+Y*.045;
   m.oval(p,V{1,.72,.91}*size,tint(0x775638,.74+.41*b),31,5,4);
  }
 }
}
}
