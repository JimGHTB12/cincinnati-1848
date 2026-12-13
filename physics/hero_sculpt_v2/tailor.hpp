#pragma once
// Sleeve drafted in the articulated arm frame. Use after hero_sculpt/drape.hpp.
// The CC0 scans determine the relative normal fluctuation, not garment colour.
namespace sculpt31 {
constexpr double flaxSlope=.1090300273,woolSlope=.048081682;
constexpr double flaxHeight=.08965062,woolHeight=.10527558;
inline double tuck31(double x){return exp(-x*x)-.638*exp(-2.7*(x-1.04)*(x-1.04));}
inline void sleeve(Mesh&m,V shoulder,V elbow,V cuff,C color,double q,bool roll,double t,bool wool){
 V arm=elbow-shoulder,fore=cuff-elbow;
 double len=arm.length()+fore.length(),joint=arm.length()/len;
 V a=arm.unit(),b=fore.unit(),axis=a.cross(b).unit();
 if(axis.length()<.1)axis=vertical(shoulder,a).i;
 double bend=acos(clamp(a.dot(b),-1.,1.));
 auto section=[&](double v){
  double w=min(.21,.79*(1-joint)),s=sat((v-joint+w)/(2*w));
  V L=shoulder+a*(len*v),R=elbow+b*((v-joint)*len);
  V center=v<joint-w?L:v>joint+w?R:elbow+a*(-len*w*(1-s)*(1-s))+b*(len*w*s*s);
  V y=mix(a,b,s).unit();
  return Basis{center,axis,y,axis.cross(y).unit()};
 };
 auto shape=[&](double u,double v){
  double th=tau*u;
  auto base=section(v);
  double compression=exp(-pow((v-joint)/.19,2));
  double inner=sat(.5-.5*sin(th)),slack=.19+.67*inner;
  double width=.071-.025*smooth(v/joint)+.008*compression;
  width+=.009*exp(-pow((v-.291)/.182,2));
  width+=roll?.012*v:.004*v;
  double crest=smooth(v/.18);
  double gather=0;
  for(int j=0;j<4;j++){
   double path=joint-.217+.116*j+.075*cos(th+q*.45+.52*j)+.022*sin(3*th+1.6*j);
   gather+=(.003+.0037*bend*slack)*tuck31((v-path)/(.026+.006*(j%2)));
  }
  double fold=.0039*sin(th*6.0+q+v*3.1+sin(th*3.0+v*5.4))+.00195*cos(th*11.-v*8.+q);
  double cap=sqrt(max(.016,1-pow(1-sat(v/.155),2)));
  double radius=cap*(width+crest*(fold+gather+.0021*exp(-pow((th-pi)/.081,2))));
  double rise=-.072*(1.-sat(v/.155))+.0063*compression*cos(th*2+q);
  return base({radius*cos(th),rise,.95*radius*sin(th)});
 };
 hero::FabricGrid shell(28,24,true,shape);
 shell.drape(t,q,0.,q,[&](V& p,V g,double v,double){
  auto f=section(v); V d=p-f.o;
  double z=d.dot(f.k),x=d.dot(f.i),r=hypot(x,z);
  double stop=(.043+.013*(1-v))*smooth(v/.145);
  if(r<stop)p=p+(f.k*z+f.i*x)*((stop-r)/max(r,.000001));
  p=mix(p,g,.04+.64*smooth((v-.838)/.162));
 });
 auto cloth=[&](double u,double v){
  double th=tau*u;
  double pleat=(wool?woolSlope:flaxSlope)*.008*(sin(22*th+q+v*6)+.41*cos(27*th-12*v+1.5*sin(3*th)));
  V radial=section(v).vec({cos(th),0,sin(th)});
  return shell(u,v)+radial*(pleat*smooth(v/.11));
 };
 int kind=wool?21:22;
 m.surface(64,58,color,kind,cloth,true,false);
 fabric(m,64,58,.387,len,wool?living_fibres::worsted:living_fibres::flax,q,color);
 // Turn the cloth back over itself and keep a rounded, irregular edge.
 auto hem=[&](double u,double v){
  double th=tau*u;
  V dir=section(1).vec({cos(th),0,sin(th)});
  double w=.0028*cos(4*th+q)+.0018*sin(9*th+q+.9*v);
  double curl=sin(pi*sat(v/.23)),tube=sin(pi*sat((v-.755)/.245));
  double height=.046*v-.006*curl+.0033*sin(3*th+q)*v+.0019*sin(6*th-v);
  double r=.003+.0057*curl+.0041*tube+.0028*sin(th*3+2.1*v+q)+w;
  return cloth(u,1.)+dir*r-b*height;
 };
 m.surface(68,21,tint(color,roll?.946:.877),kind,hem,true,false);
 for(double v:{.21,.89})m.sweep(68,.00069,tint(color,.814),kind,[&](double u){return hem(u,v);},5,b);
 for(int i=0;i<74;i++){
  double u=(i+.083)/74.;
  m.rod(hem(u,.86),hem(u+.0083,.86),.00034,tint(color,1.14),22,4);
 }
}
}
