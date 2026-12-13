#pragma once
#include "cage.hpp"
namespace sculpt31 {
inline double bell28(double x){return exp(-x*x);}
template<class Mapper>
inline void skin(Mesh& m,hand::Sculpt& sculpt,V pigmentBase,bool reverse,Mapper map,bool worker=false){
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
  V p=tag.p,n=normals[i].unit(),hue=pigmentBase;
  // Dermal colour and knuckle relief travel with the same subdivision mesh.
  double v=tag.axis.x,ang=atan2(tag.axis.z,tag.axis.y);
  int k=lround(tag.digit);
  if(k>=0&&v<1.02){
   bool thumb=k==4;
   double bed=worker?(thumb?1.42:1.56):(thumb?-.22:.94);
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
   double half=thumb?.705:.676;
   double x=a/half,z=(v-(thumb?.138:.14)-.009*side)/(thumb?.079:.089);
   double border=pow(pow(abs(x),2.16)+pow(abs(z),2.17),1./2.165);
   double plate=1-smooth((border-.922)/.115);
   double fold=bell28((border-1.075)/.084);
   double cuticle=bell28((border-1.18)/.16)*smooth((z+.38)/.74);
   double tip=(1-smooth((z+.87+.064*x*x)/.094))*plate;
   double moon=smooth((z-.62-.38*x*x)/.24);
   relief+=plate*(.143+.016*cos(x*24))-.169*fold+.203*cuticle+.031*tip;
   hue=mix(hue,V{202,151,142}+V{6,13,15}*moon+V{25,34,25}*tip,plate);
   hue=hue-V{16,21,14}*fold+V{11,12,7}*cuticle;
   if(k!=0&&k!=4)hue=hue*.935;
   p=p+n*relief;
  }else{
   double tendon=bell28((p.z+9+.17*(p.x-80)+1.2*sin(.12*p.x))/2.5)
                 *bell28((p.x-118)/32)*max(0.,n.y);
   hue=hue-V{18,4,1}*tendon;
   p=p+n*(.41*tendon);
  }
  p=map(i,p,hue);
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
  if(reverse)swap(f[1],f[3]);
  m.quad(begin+f[0],begin+f[1],begin+f[2],begin+f[3],c,14);
 }
 }
}
