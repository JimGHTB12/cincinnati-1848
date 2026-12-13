#pragma once
// Continuous cheek, mandible and forehead section with local feature relief.
// Facing +X. The horizontal sections are in metres relative to the eye line.
inline double gaussian(double x){return exp(-x*x);}
inline double bump(double u,double v){return exp(-u*u-v*v);}
inline double spline(double a,double b,double c,double d,double t){
 return b+.5*t*(c-a+t*(2*a-5*b+4*c-d+t*(3*(b-c)+d-a)));
}
template<size_t N> Ring section(const Ring (&r)[N],double y){
 int j=0;
 while(j<int(N)-2&&r[j+1].y<y)j++;
 double k=sat((y-r[j].y)/(r[j+1].y-r[j].y));
 auto value=[&](double Ring::*p){
  return spline(r[max(j-1,0)].*p,r[j].*p,r[j+1].*p,r[min(j+2,int(N)-1)].*p,k);
 };
 return {y,value(&Ring::rx),value(&Ring::rz),value(&Ring::x),value(&Ring::z)};
}
struct FaceShape{
 double q,age,jaw,nose,blink;
 FaceShape(int id,double t,bool female):q(id*2.39996),age(rand01(id+830)),jaw((female?.91:1.)*(1.+.061*sin(q))),
 nose((female?.87:1.)*(1+.14*sin(1.83*q))),blink(1.-.97*pow(max(0.,cos(t*(1.21+.17*cos(q))+q+.42*sin(.74*t+q))),380.)){}
 V contour(double angle,double y)const{
  static constexpr Ring shape[]={
   {-.106,.017,.02,.057},{-.1,.037,.034,.05},{-.089,.059,.045,.031},{-.08,.069,.052,.018},
   {-.067,.079,.057,.012},{-.053,.086,.061,.007},{-.03,.093,.068,.002},
   {-.013,.096,.075,-.001},{.004,.098,.075,-.006},{.023,.102,.076,-.006},
   {.047,.1,.078,-.006},{.074,.091,.072,-.009},{.096,.075,.064,-.012},
   {.111,.054,.047,-.014},{.123,.016,.014,-.015}};
  Ring k=section(shape,y);
  double z=k.rz*sin(angle)*(1.+(jaw-1.)*(1.-smooth((y+.069)/.107)));
  double x=k.x+k.rx*cos(angle),az=abs(z);
  if(cos(angle)>0){
   double side=z>0?1:-1;
   // Recessed socket below a curved supraorbital ridge, with malar volume.
   double eye=az-.033-.0018*sin(q)*side;
   double eyeY=y-.001-.002*sin(45*az+q)*side;
   x-=.0081*bump(eye/.022,eyeY/.011);
   x+=.0064*bump(eye/.023,(eyeY-.013+.002*cos(101*eye))/.01);
   x+=.0082*bump((az-.043)/.022,(y+.021)/.016);
   x-=.004*age*bump((az-.043)/.014,(y+.051)/.015);
   // Nose bridge, ala and chin. The relief stays continuous into the cheek.
   x+=nose*(.018*bump(z/.010,(y+.014)/.029)+.014*bump(z/.01,(y+.033)/.009)
            +.008*bump((az-.012)/.006,(y+.035)/.005));
   x+=.0037*bump(z/.024,(y+.055)/.008)+.0049*bump(z/.023,(y+.087)/.013);
   x-=.0021*bump((az-.021+.34*(y+.049))/.006,(y+.05)/.012);
   x-=.0019*bump(z/.004,(y+.048)/.008);
   x+=.009*gaussian((az-.043)/.032)*gaussian((y+.045)/.056);
  }
  return {x,y,z};
 }
 V point(double z,double y)const{
  double a=asin(clamp(z/.075,-.98,.98));
  for(int i=0;i<2;i++)a+=clamp((z-contour(a,y).z)/(.075*cos(a)),-.15,.15);
  return contour(a,y);
 }
};
void portrait(Mesh&m,Person p,double t,C skin,C h,bool woman){
 FaceShape f(p.id,t,woman);
 double q=f.q;
 int first=m.verts.size();
 int begin=m.faces.size();
 constexpr int cols=48,rows=44;
 m.surface(cols,rows,skin,14,[&](double u,double v){
  // Concentrate angular samples in the anterior half and rows below the eye.
  double a=tau*u;
  return f.contour(a-.52*sin(a),-.106+.229*pow(v,1.26));
 },true,true);
 for(int j=0;j<rows;j++)for(int i=0;i<cols;i++){
  double a=tau*(i+.5)/cols,y=-.106+.229*pow((j+.5)/rows,1.26);
  V v=f.contour(a-.52*sin(a),y);
  double warm=bump((abs(v.z)-.046)/.022,(y+.024)/.022);
  double shade=1.-.13*bump((abs(v.z)-.034)/.02,(y-.001)/.012)-.067*gaussian((y+.082)/.027);
  if(!woman)shade-=.091*gaussian((y+.084)/.029);
  auto col=tint(skin,shade);
  RGB rgb{uint8_t((col>>16)*(1+.045*warm)),uint8_t(((col>>8)&255)*(1-.044*warm)),uint8_t((col&255)*(1-.059*warm))};
  int j0=begin+(j*cols+i)*2;m.colors[j0]=m.colors[j0+1]=rgb;
 }
 for(int s:{-1,1}){
  double z=s*(.033+.0018*sin(q)*s);
  auto eye=[&](double u,double v){
   double a=2*u-1;
   double zz=z+s*a*.014;
   double y=.001+.002*sin(45*abs(zz)+q)*s+.0014*a+(.001+.005*f.blink)*(.988-.91*a*a)*(v-.5);
   return f.point(zz,y)+X*(.0016+.0022*(1-a*a));
  };
  m.surface(12,4,0x8f735e,14,eye,false);
  m.surface(6,4,0x30231d,14,[&](double u,double v){return eye(.325+u*.328,v)+X*.0005;},false);
  m.sweep(11,.00121,tint(h,.79),10,[&](double u){return eye(u,1)+X*.00085;},5,X,.42);
  m.sweep(13,.0031,h,10,[&](double u){
   return f.point(s*(.013+.043*u),.012+.006*sin(pi*u)-.004*u+.001*s*sin(q))+X*.001;
  },6,X,.37);
  m.oval(f.point(.01*s,-.038)+X*.001,{.0014,.0018,.0033},tint(skin,.39),14,8,4);
  m.oval({-.011,-.019,.073*s},{.015,.028,.01},tint(skin,.91),14,13,8);
  m.oval({-.01,-.018,.082*s},{.008,.014,.003},tint(skin,.66),14,10,6);
  m.sweep(15,.0026,skin,14,[&](double u){
   double a=4.54*u-.3;return V{-.011+.012*cos(a),-.018+.024*sin(a),.081*s};
  },6,Z,.68);
  m.oval({.013,-.005,.074*s},{.012,woman?.042:.024+.008*(p.id%4),.006},h,10,11,6);
 }
 m.surface(18,5,tint(skin,.786),14,[&](double u,double v){
  double a=2*u-1;
  return f.point(.023*a,-.061+.0017*a*a+.008*(v-.5)*(.99-.87*a*a))+X*(.0021*sin(pi*u));
 },false);
 m.sweep(16,.00082,tint(skin,.38),14,[&](double u){
  double a=2*u-1;return f.point(.023*a,-.061+.0017*a*a)+X*.0027;
 },5,X);
 m.imprint(first,12,Z,Y);
 // A wavy part falls to the ears and irregular nape. Locks use tapered
 // swept sections, not spheres. Longer temple locks under bonnets.
 auto hairline=[&](double u,double v){
  double a=.704+u*(tau-1.408);
  double y=.078-v*(.113+.03*cos(a+pi)+.012*sin(a*4+q)+.006*sin(13*a));
  V b=f.contour(a,y);
  return b+V{cos(a),0,sin(a)}*(.007+.012*sin(v*pi)+.003*cos(27*a+3*v));
 };
 m.surface(44,12,h,10,hairline,false);
 for(int i=0;i<39;i++){
  double seed=rand01(p.id*41+i);
  m.sweep(9,.0065+.003*seed,tint(h,.82+.32*seed),10,[&](double u){
   double a=(i+.5)/39.+.014*sin(u*6+seed*3);
   return hairline(a,.18+u*(.74+.138*seed))+V{-.003,.004*sin(7*u+3*seed),.003*cos(6*u+i)};
  },5,X,.12);
 }
 if(!woman&&p.id%4==0){
  for(int s:{-1,1})m.sweep(13,.006,h,10,[&](double u){
   return f.point(u*.033*s,-.049-.015*u*u)+X*.004;
  },6,X,.43);
 }
}
