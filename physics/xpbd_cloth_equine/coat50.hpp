#pragma once
// Include after horse50.hpp. Drape the short undercoat over the immutable
// Loop mesh. The muscle and tack response stays in rest coordinates.
namespace fifty {
struct Press {
 double girth,rump,collar;
 explicit Press(double x,double y,double z){
#ifdef FIFTY_MOUNT_08
  // Match the moving collar, girth and rump sections of #08 rigC.
  girth=x+.065-.069*(y-1.17);
  rump=x+.656-.041*(y-1.171);
  collar=x-.634+.465*(y-1.371);
#else
  double angle=atan2(z/.366,(y-1.193)/.396);
  girth=x+.083-.031*sin(2*angle);
  rump=x+.617+.07*sat(atan2(z,y-1.207)/2.08);
  collar=x-.686+.401*(y-1.314);
#endif
 }
};
struct Fibre {
 Point shift{V{}},extension{V{}},support{V{}};
 explicit Fibre(V p,V n){
  double x=p.x,y=p.y,z=abs(p.z);
  auto [girth,rump,collar]=Press(x,y,z);
  double vertical=smooth((y-.91)/.135);
  double press=bump(girth/.042,0)+.61*bump(rump/.023,0)*vertical
              +1.36*bump(collar/.053,0)*vertical;
  double shoulder=x-.519+.36*(y-1.25);
  double side=smooth((z-.062)/.11);
  double back=x+.727+.311*(y-1.234);
  double fore=side*(.0069*bump(shoulder/.092,(y-1.28)/.209)
                   -.0047*bump((shoulder+.11)/.043,(y-1.29)/.21));
  double croup=side*(.0082*bump(back/.135,(y-1.23)/.231)
                    -.0041*bump((back-.143)/.043,(y-1.2)/.178));
  double triceps=side*.0062*bump((x-.456-.36*(y-1.031))/.092,(y-1.07)/.148);
  double cannon=x-(x>0?.596:-.75);
  double cord=(.0031*gaussian((cannon+.028)/.016)-.0023*gaussian((cannon+.005)/.011))
              *gaussian((y-.376)/.122);
  double fetlock=.0031*bump(cannon/.058,(y-.219)/.054);
  // The overlap must live inside the farrier's collar at the cut, even
  // under breakover. The coronet emerges from beneath the longer hairs.
  V axis{(x>0?.65:-.68)-.031,y,copysign(.18,p.z)};
  V fit=(axis-p)*(.408*smooth((.156-y)/.052));
  V flow{x*31.,(y+.22*x)*88.,p.z*83.};
  double grain=.00083*(hero::field(flow,832)-.5)+.00051*(hero::field(p*106.,231)-.5);
  shift=fit+n*(grain-.0034*press);
  extension=n*(fore-.71*croup);
  support=n*(.47*fore+.74*croup+triceps+cord+fetlock);
 }
};
struct LoadedCoat {
 vector<Fibre> fibres;
 vector<array<C,4>> dyes;
 explicit LoadedCoat(const Template& mesh){
  vector<V> normals(mesh.skin.size());
  for(auto [a,b,c]:mesh.faces){
   V p=mesh.skin[a].p;
   V n=(mesh.skin[b].p-p).cross(mesh.skin[c].p-p);
   for(int k:{a,b,c})normals[k]=normals[k]+n;
  }
  fibres.reserve(normals.size());
  for(size_t k=0;k<normals.size();k++)fibres.emplace_back(mesh.skin[k].p,normals[k].unit());
  dyes.resize(mesh.faces.size());
  for(size_t j=0;j<mesh.faces.size();j++){
   auto [a,b,c]=mesh.faces[j];V p=(mesh.skin[a].p+mesh.skin[b].p+mesh.skin[c].p)*(1./3);
   double x=p.x,y=p.y,z=abs(p.z);
   double flank=smooth((z-.046)/.132);
   auto [girth,rump,collar]=Press(x,y,z);
   double rub=(.123*gaussian(collar/.083)+.078*gaussian(girth/.069))*smooth((y-.87)/.202);
   double dust=hero::field(p*24.,752),tuft=hero::field({29*x,98*(y-.29*x),91*p.z},320);
   double silt=hero::field({51*x,15*y,48*p.z},219);
   double dapple=hero::field(p*13+X*(.443*sin(17*y)),307);
   double band=smooth((.96-y)/.71),belly=bump((x+.08)/.411,(y-.877)/.15);
   double tip=smooth((.35-y+.056*(dust-.5))/.19);
   for(int id=0;id<4;id++){
    double mark=hero::field(p*3.71,61+id);
    double value=.967+.121*(mark-.5)+.109*(tuft-.5)+.081*(dust-.5)+.063*(y-1.1)-rub
      +(.037+(id==2?.076:0))*(gaussian((dapple-.414)/.109)-.33)*flank-band*(id==2?.121:.282);
    // Retain the soft value of the pale hair mass. Fine tuft contrast
    // is already carried continuously by the filtered rest-space shader.
    if(id==2){
     double plane=.964+.077*(mark-.5)+.058*(y-1.1)-rub-.121*band;
     value+=.78*smooth((y-.58)/.342)*(plane-value);
    }
    C col=tint(hero::coat(id),value);
    if((id==1&&x>0&&p.z<0)||(id==3&&x<0))
      col=hero::blendDye(col,0xb4a591,smooth((.286+.086*dust+.046*tuft-y)/.072));
    col=hero::blendDye(col,0x80634b,.178*belly*(.6+dust));
    col=hero::blendDye(col,0x74583e,tip*(.051+.335*smooth((silt-.313)/.421)));
    dyes[j][id]=col;
   }
  }
 }
};
inline void coatedHide(Mesh&m,V body,const Basis&neck,const hide::Limb* pose,int id,double t){
 const auto&r=rig50();static const LoadedCoat coat(r);
 Palette x(body,neck,pose,id,t);
 double active[4],loaded[4];
 for(int i=0;i<4;i++){
  life28::Recruitment muscle(pose[i],body,i);
  active[i]=muscle.protract+.46*muscle.bend;
  loaded[i]=muscle.weight-.47;
 }
 int base=m.verts.size();m.verts.reserve(base+r.skin.size());
 if(id==2)m.softPatch(base,r.skin.size(),m.faces.size(),r.faces.size());
 for(size_t j=0;j<r.skin.size();j++){
  auto w=r.skin[j];const auto& f=coat.fibres[j];
  if(m.binding())m.rest(base+j,(id==2?28.:4.)+w.p.x,w.p.y);
  w.p=w.p+f.shift+V(f.extension)*active[w.leg]+V(f.support)*loaded[w.leg];
  m.point(x(w));
 }
 double damp=id==2?smooth((t-2.6)*.46):0.;
 for(size_t j=0;j<r.faces.size();j++){
  auto [a,b,c]=r.faces[j];C color=coat.dyes[j][id];
  if(damp>0){
   double y=(r.skin[a].p.y+r.skin[b].p.y+r.skin[c].p.y)/3.;
   color=tint(color,1.-.16*damp*smooth((.452-y)/.218));
  }
  m.tri(base+a,base+b,base+c,color,23);
 }
}
}
