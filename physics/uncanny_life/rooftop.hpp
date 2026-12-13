#pragma once
#include "knuckle.hpp"
// Front pinion of module's sliding box. World Y up. Distances in metres.
// The barrel, rack and wheel live with the camera geometry in architecture.
// Index and thumb roll on opposite sides of the knurl, about its local X axis.
namespace life28 {
constexpr Basis pinion{{291.03803765,19.95193926,510.65785363},
 {-.88304248,.14152327,.44744513},{.12624169,.98993493,-.06396774},
 {-.45199449,0,-.89202073}};
struct Brush {
 double reach,load,slide;
 V shift;
 explicit Brush(double t){
  reach=smooth((t-.63)/.63)*smooth((2.47-t)/.52);
  load=smooth((t-1.26)/.064)*smooth((1.95-t)/.13);
  slide=smooth((t-1.26)/.3);
  double a=.289-.463*slide;
  double r=.01919+.00836-.00031*load;
  shift=V{.0018,r*cos(a),r*sin(a)}+
    V{.198,.041+.018*slide,.049}*(1-reach)+V{0,.032,.013}*sin(pi*reach);
 }
};
inline double bell28(double x){return exp(-x*x);}
inline void rooftop(Mesh&m,double t){
 Brush action(t);
 auto root=m.local(pinion*Basis{action.shift});
 double release=1-action.reach;
 double breath=.0013*sin(1.91*t);
 hand::Sculpt sculpt;
 V offset=action.shift*1000;
 sculpt.pose(t,release,action.slide,action.load,breath*1000,offset);
 auto& cage=sculpt.s;
 vector<V> normals(cage.a.size()),pigment;
 for(const auto& f:cage.q){
  V n=(cage.a[f[2]].p-cage.a[f[0]].p).cross(cage.a[f[3]].p-cage.a[f[1]].p);
  for(int i:f)normals[i]=normals[i]+n;
 }
 int begin=m.verts.size();
 pigment.reserve(cage.a.size());
 for(int i=0;i<int(cage.a.size());i++){
  const auto& tag=cage.a[i];
  V p=tag.p,n=normals[i].unit(),hue{194,139,107};
  // Dermal colour and knuckle relief travel with the same subdivision mesh.
  double v=tag.axis.x,ang=atan2(tag.axis.z,tag.axis.y);
  int k=lround(tag.digit);
  if(k>=0&&v<1.02){
   bool thumb=k==4;
   double bed=thumb?.094:1.15;
   double a=hand::wrap(ang-bed);
   double dorsal=bell28(a/1.13),side=sin(a),palmar=bell28(hand::wrap(a-pi)/1.16);
   double folded=v-.016*side*side-.0033*sin(6*ang+.84*k);
   double crease=0;
   for(double u:{.306,.329,.609,.638,.661}){
    double f=(folded-u)/(.0061+.0024*palmar);
    crease+=bell28(f)-.46*bell28((f-1.6)/1.5);
   }
   double joint=bell28((v-.322)/.066)+bell28((v-.635)/.092);
   double pink=.93*bell28((v-.11)/.145)+.58*joint;
   double vein=bell28((ang-.6-.18*sin(17*v))/ .15)*bell28((v-.705)/.218);
   double noise=.027*sin(14*ang+48*v+.8*sin(61*v));
   double relief=-(.066+.147*dorsal+.157*palmar)*crease+.22*vein+noise;
   hue=hue+V{9,-10,-6}*pink-V{14,11,8}*crease-V{18,4,-1}*vein;
   hue=hue+V{8,8,7}*(.42*sin(ang*4+v*9)+.38*sin(v*31+ang*3));
   // Rounded nail grows out of a recessed lateral fold. Its free margin,
   // plate and proximal crescent are a part of the skin mesh: no overlay.
   double half=thumb?.731:.695;
   double x=a/half,z=(v-(thumb?.138:.14)-.009*side)/(thumb?.079:.089);
   double border=pow(pow(abs(x),2.75)+pow(abs(z),2.45),1./2.6);
   double plate=1-smooth((border-.922)/.115);
   double fold=bell28((border-1.075)/.084);
   double cuticle=bell28((border-1.18)/.16)*smooth((z+.38)/.74);
   double tip=(1-smooth((z+.87+.064*x*x)/.094))*plate;
   double moon=smooth((z-.62-.38*x*x)/.24);
   relief+=plate*(.143+.016*cos(x*24))-.128*fold+.185*cuticle+.031*tip;
   hue=mix(hue,V{198,143,129}+V{6,13,15}*moon+V{15,26,17}*tip,plate);
   hue=hue-V{16,21,14}*fold+V{11,12,7}*cuticle;
   if(k!=0&&k!=4)hue=hue*.935;
   p=p+n*relief;
  }else{
   double tendon=bell28((p.z+9+.17*(p.x-80)+1.2*sin(.12*p.x))/2.5)
                 *bell28((p.x-118)/32)*max(0.,n.y);
   hue=hue-V{18,4,1}*tendon;
   p=p+n*(.41*tendon);
  }
  // The stationary knurl has 103 teeth; support the pads on the outer
  // envelope. Displace along the section radius, preserving axial shear.
  // Tissue rolls with the tooth instead of sliding the distance from
  // the bone centre to the actual patch. Torsion dissipates toward the DIP.
  if(k==0||k==4){
   V pivot=k==4?sculpt.thumbPivot:V{0,-.344,-.21};
   double carry=(.289-.463*action.slide)*(1-smooth((p.x-pivot.x-6)/29))
        *smooth((t-.935)/.3)*smooth((2.173-t)/.25);
   V d=p-pivot;
   p=pivot+V{d.x,d.y*cos(carry)-d.z*sin(carry),d.z*cos(carry)+d.y*sin(carry)};
  }
  // Angle the hand out of the plane of the camera's front log.
  double turn=.334*smooth((p.x-6)/22)*smooth((191-p.x)/96);
  p=yaw(turn)(p-X*4)+X*4;
  V q=p+offset;
  double r=hypot(q.y,q.z);
  if(abs(q.x)<9.&&r<20.7&&r>2.){
   double margin=19.41-.375*max(0.,abs(q.x)-2.45);
   double d=margin-r;
   double push=d>.285?d:d<-.285?0:pow(d+.285,2)/1.14;
   p=p+V{0,q.y,q.z}*(push/r);
   hue=hue+V{10,17,14}*sat(push/.52);
  }
  int index=m.point(p*.001);
  if(m.binding()){
   // Oblique rest projection across the back of the hand, including the
   // fleshy radial side. Use a continuous chart through both finger webs.
   m.rest(index,16.+.001*(p.z-.53*p.y),.001*(p.x+.29*p.y));
  }
  pigment.push_back(hue);
 }
 auto channel=[](double x){return unsigned(clamp(lround(x),0l,255l));};
 for(auto f:cage.q){
  V rgb=(pigment[f[0]]+pigment[f[1]]+pigment[f[2]]+pigment[f[3]])*.25;
  C c=channel(rgb.x)<<16|channel(rgb.y)<<8|channel(rgb.z);
  m.quad(begin+f[0],begin+f[1],begin+f[2],begin+f[3],c,14);
 }
 V wrist{.164,-.018+breath,-.032};
 V cuff=wrist+V{.055,-.018,-.004},elbow=cuff+V{.242,-.104,-.051};
 {
  auto turn=m.local(vertical(cuff,cuff-wrist));
  m.loft({{-.037,.033,.032},{-.036,.036,.035},{-.029,.037,.036},{.015,.039,.037}},0xd4c8ad,22,36,.001);
  m.oval({0,-.017,.037},{.005,.005,.0015},0xb4a784,22);
 }
 m.surface(38,33,0x37363a,21,[&](double u,double v){
  double a=tau*u,r=.049+.008*v+.003*sin(a*8+6*v)+.003*sin(45*v+3*cos(a))*v;
  return vertical(mix(cuff,elbow,v),elbow-cuff)({r*cos(a),0,.94*r*sin(a)});
 },true,true);
}
}
