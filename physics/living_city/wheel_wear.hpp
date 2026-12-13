#pragma once
#include "suspension.hpp"
// The puddle boundaries are from the 240Hz obstruction solve in
// terrain_levee/data/rut_stats.json. Measure *arc distance* on each tire,
// so the wetting wave follows wooden spokes rather than world pixels.
namespace wheelwright {
struct Wet {
 double radius,travel,start,stop;
 bool active;
 Wet(double r,double d,double side):radius(r),travel(d),active(side<0){
  start=ride::distance(r<.6?42.0083333333333:43.5541666666667);
  stop =ride::distance(r<.6?43.9875:45.6583333333333);
 }
 double at(double a,double depth)const{
  if(!active||travel<start||depth>.057)return 0.;
  double angle=pi-a;
  double d=radius*(angle+tau*ceil((start/radius-angle)/tau));
  if(d>stop)return 0.;
  double h=.0325*smooth((d-start)/.146)*smooth((stop-d)/.219);
  h+=.0037*sin(23*a)+.0024*sin(19*a+15.7);
  double touch=sqrt(max(0.,(h-depth)*(2*radius-h+depth)));
  double coating=smooth((h+.013-depth)/.017);
  return coating*smooth((travel-d+touch)/.015)*exp(-max(0.,travel-d)/4.93);
 }
};
inline void mark(Mesh&m,int face,C c){
 m.colors[face]=m.colors[face+1]={uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
}
template<class A>void friction(Mesh&m,int first,const A&shape,int rows,int n,int seed,const Wet& wet,bool tire){
 for(int i=0;i<rows-1;i++)for(int j=0;j<n;j++){
  double a=tau*(j+.5)/n;
  double dep=wet.radius-.5*(shape[i].r+shape[i+1].r);
  double w=wet.at(a,dep);
  double p=rand01(seed+17*j+541*i),k=rand01(seed+83*(j/5)+i);
  double chatter=.92+.081*k+.061*p+.016*cos(19*a);
  C c=0;
  if(tire){
   c=i==3?0x675f57:i==2||i==4?0x5b5348:0x4d4234;
   if(p<.093)c=0x64472f;
   if(p>.96&&dep<.008)c=0x857867;
   chatter*=1.-w*(.27+.19*k);
  }else{
   c=dep<.025||dep>.054?0x543a2b:0x493326;
   if(p<.047)c=0x805d3f;
   if(p>.96&&dep<.022)c=0x745138;
   chatter*=1.-w*.388;
  }
  mark(m,first+2*(i*n+j),tint(c,chatter));
 }
}
// The exposed boss is fixed to the nave while the thrust washer and axle
// pin sit on the spindle. Grease accumulates under the rolled lip.
inline void boss(Mesh&m,double s,int seed){
 auto face=[&](double z){return Z*(s*z);};
 auto washer=[&](double z,double r,double w,C c,int k){
  m.rod(face(z),face(z+w),r,c,k,36);
  m.rod(face(z+w-.001),face(z+w+.0024),r,tint(c,1.06),k,36,r-.003);
 };
 washer(.123,.077,.008,0x524637,5);
 washer(.132,.069,.006,0x28221c,5);
 washer(.138,.066,.009,0x64482b,12);
 washer(.146,.058,.011,0x85613b,12);
 washer(.157,.051,.002,0x4c3827,5);
 m.rod(face(.16),face(.17),.043,0x89613b,12,8);
 m.rod(face(.17),face(.174),.043,0x976f45,12,8,.038);
 m.rod(face(.174),face(.178),.028,0x352d24,5,20,.026);
 m.rod(face(.177),face(.188),.018,0x524236,5,8);
 m.rod(face(.188),face(.191),.018,0x65503a,5,8,.015);
 for(int k=0;k<35;k++){
  double a=tau*rand01(k+seed),r=.052+.012*rand01(k+seed+31);
  V d{sin(a),cos(a),0},e=d.cross(Z);
  V p=face(r>.058?.1477:.1575)+d*r;
  V b=p+e*(.0027+.015*rand01(seed+k*7));
  m.rod(p,b,.00068,rand01(k*8+seed)>.53?0x3c2e1d:0x927042,12,4,.00028);
 }
}
// Mineral wicks entrained in a grazing splash, plus raised remnants of mud
// in the hooked edge where a tire was shrunk onto the ash felloe.
inline void residue(Mesh&m,double r,double half,double s,int seed,const Wet& wet){
 for(int k=0;k<174;k++){
  int key=seed+739*k;
  double a=tau*rand01(key),depth=.0161+.038*pow(rand01(47+key),1.53);
  V side=Z*s;
  double scale=.139+.997*rand01(key+39);
  double len=.0026+.0317*scale*scale,width=.00087+.00318*rand01(key+57);
  double w=wet.at(a,depth-.013);
  C dye=tint(0x8a6247,(.66+.416*rand01(key+11))*(1.-.431*w));
  auto line=[&](double u){
   double b=a-u*len/(r-depth);
   double rr=r-depth-(.004+.007*scale)*u*u;
   return V{sin(b)*rr,cos(b)*rr,0}+side*(half+.00031);
  };
  m.sweep(4,width,dye,19,line,5,Z,.117);
  if(k%3==0)m.oval(line(.12),V{width*1.77,width*1.07,width},dye,19,7,4);
 }
 for(int j=0;j<51;j++){
  int key=seed+523*j;
  double a=rand01(key)*tau,length=.003+.031*rand01(key+5);
  V p=V{sin(a)*(r-.007),cos(a)*(r-.007),s*(half+.00582)};
  double w=wet.at(a,.006);
  C scratch=tint(0x837661,(.71+.378*rand01(key+41))*(1-.47*w));
  m.rod(p,p+V{cos(a),-sin(a),0}*length,.00074,scratch,5,4,.00025);
 }
}
}
