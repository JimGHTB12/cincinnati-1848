#pragma once
namespace hero {
template<class Curve> inline void lockHair(Mesh&m,Curve curve,int n,double radius,C c,double seed){
 V axis={cos(seed),.21,sin(seed)};
 int start=m.verts.size();
 for(int i=0;i<=n;i++){
  double u=double(i)/n;
  V p=curve(u),dir=(curve(sat(u+.004))-curve(sat(u-.004))).unit();
  axis=(axis-dir*axis.dot(dir)).unit();
  V b=axis.cross(dir);
  double r=radius*(1.-.968*pow(u,1.58));
  V w=(axis*cos(1.66*u)+b*sin(1.66*u))*r;
  m.point(p-w);m.point(p+w);
  if(i){int a=start+2*i;m.quad(a-2,a-1,a+1,a,tint(c,.966+.054*u),23);}
 }
}
inline void finishHorse(Mesh&m,V body,const Basis& neck,const Basis& headFrame,const hide::Limb* pose,int id,double t,double theta,double speed){
 double seed=id*2.391;
 C hair=id==2?0x564c42:0x241b17;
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
 {
  auto place=m.local(neck);
  for(int j=0;j<544;j++){
   double v=(j+rand01(j+87))/544.,r=rand01(j+762),q=rand01(j+657);
   double s=(id%2? -1:1)*(q<.142?-1:1);
   V root={-.196+.552*v,.155+.49*v+.058*sin(pi*v),.029*sin(q*tau)};
   auto strand=[&](double u){
    double gust=.024*sin(4*t+v*8-3*u)+.016*speed*sin(theta-1.4*u);
    double wave=.016*sin(10*u+v*28+2*q);
    return root+V{-.126*sin(pi*u)-.038*u+u*(gust+wave),
     .061*sin(pi*u)-(.141+.122*r+.027*sin(27*v))*u*u+u*wave,
     s*((.216-.074*v)*sin(1.69*u)+u*(wave+.032*q+gust))};
   };
   C dye=tint(hair,.69+.72*r);
   if(j%13==0)m.sweep(12,.012,dye,23,strand,5,X,.063);
   else lockHair(m,strand,13,j%3?.0037:.0011,dye,tau*q);
  }
 }
 {
  auto place=m.local(headFrame);
  Poll poll{id,t};poll.draw(m);
  for(int j=0;j<142;j++){
   double q=rand01(j+223),r=rand01(j+811),s=.078*(q-.5);
   auto forelock=[&](double u){
    double y=.15-(.148+.084*r)*u;
    V p=poll.skin((s+.022*u*sin(4*u+3*q+t*1.7)+.032*u)/.108,y);
    return p+V{.006+.024*sin(pi*u)+.012*r,.041*sin(pi*u),0};
   };
   lockHair(m,forelock,13,.0013+.0026*q,tint(hair,.79+.62*r),q*tau);
  }
 }
 for(int i=0;i<4;i++){
  auto limb=pose[i];
  V ankle=limb.fetlock,heel=limb.hoof;
  for(int j=0;j<86;j++){
   double a=tau*rand01(j+61),r=rand01(j+339);
   V out=X*cos(a)+Z*sin(a);
   auto fringe=[&](double v){
    return mix(ankle,heel,.54*v)+out*(.038+.02*sin(pi*v)+.022*r*v)+V{-.026*v*v,.013-.029*r*v,0};
   };
   lockHair(m,fringe,5,.0027,tint(id==2?0x958675:0x39291f,.72+.65*r),a);
  }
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
