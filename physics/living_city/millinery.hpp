#pragma once
// Crown, front, cheek pieces and neck curtain are shaped separately.
// All dimensions in the actor's eye frame. Contrast is dyed cloth and
// straw edging, never a view-dependent outline.
namespace milliner {
inline RGB colour(C c){return {uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};}
inline void bonnet(Mesh&m,const Person&p,double q,double t){
 C cover=p.id==39?0x564434:p.id%2?0xb29a74:p.id==20?0x79624f:0x8d785f;
 C ribbon=p.id==39?0xaa936b:p.id%2?0x794d3c:p.cloth;
 C lace=p.id==39?0xd2bea2:p.id%2?0xdbcdb0:0xc4b292;
 double sway=.017*sin(t*3.611+q)+.011*cos(2.81*t-q);
 auto crown=[&](double u,double v){
  double a=tau*u,c=cos(a),s=sin(a);
  double taper=sqrt(max(.003,1.-pow(1.-v,4.4)));
  double tuck=.0031*sin(19*a+.62*v)+.0017*sin(31*a+sin(3*a+q)-v);
  double r=taper*(1.+(.36+.376*smooth((v-.692)/.27))*tuck/.1);
  return V{-.171+.139*v-.019*c*(1-smooth((1-v)*2))+.0025*cos(8*a+q)*v,
           .021+(.108+.007*v)*r*c+.008*v,
           (.094+.012*v)*r*s};
 };
 m.surface(76,21,cover,22,crown,true,true);
 fabric(m,76,21,.592,.172,living_fibres::flax,q,cover,true);
 // Folded neck curtain extends below the hair and over the upper collar.
 auto curtain=[&](double u,double v){
  double a=(2*u-1)*1.413;
  double radial=.115+.042*v+.009*sin(16*a+q+2*v)+.006*cos(a*23+q-v);
  return V{-.028-radial*cos(a)+.011*v-.02*v*v,
           -.007-.135*v+.025*v*sin(a)*sin(a)+.004*sin(9*a+q)*v,
            radial*sin(a)+.004*v*sin(t*3.13+q-4*v)};
 };
 m.surface(64,11,cover,22,curtain,false);
 m.sweep(59,.0028,tint(ribbon,.853),22,[&](double u){return curtain(u,1);},6,Y);
 // The face edge flares over the brow and closes towards the ears.
 auto front=[&](double u,double v){
  double a=(u-.5)*4.99,c=cos(a),s=sin(a);
  double scallop=.0031*sin(23*a+q)*pow(v,3);
  return V{-.055+v*(.13+.068*c)+.017*sin(pi*v)-.018*(1.-v)*c,
   .023+(.111+.028*v+.017*v*v+scallop)*c-.012*v,
   (.103+.014*v+.015*v*v+scallop)*s};
 };
 m.surface(81,16,tint(cover,1.075),22,front,false);
 fabric(m,81,16,.611,.201,living_fibres::flax,q,tint(cover,1.075));
 m.sweep(87,.0042,ribbon,21,[&](double u){return front(u,1);},7,X);
 m.surface(96,5,lace,22,[&](double u,double v){
  double a=(u-.5)*4.99,crimp=.009+.006*sin(134*u+q)+.002*sin(271*u);
  return front(u,.919+.062*v)-V{0,cos(a),sin(a)}*(.001+crimp*v);
 },false);
 // Pleated band and bias binding break the plain surface at the crown.
 auto band=[&](double u,double v){
  double a=tau*u;
  V p=crown(u,.633+.237*v+.038*sin(2*a+q));
  return p+V{0,cos(a),sin(a)}*(.005+.0021*sin(14*v+a));
 };
 m.surface(68,8,ribbon,21,band);
 for(double v:{.02,.94})m.sweep(55,.00161,tint(ribbon,1.37),22,[&](double u){return band(u,v);},5,X);
 for(int s:{-1,1}){
  m.surface(9,20,ribbon,21,[&](double u,double v){
   V start=front(s>0?.943:.057,.157);
   V end={.067,-.127,.006*s};
   return mix(start,end,v)+V{.019*sin(pi*v)+.021*(u-.5),-.012*sin(pi*v),
                s*(.013*sin(pi*v)+.0013*sin(19*u))};
  },false);
  auto loop=[&](double u){
   double a=tau*u;
   return V{.075+.011*sin(a),-.134+.0134*sin(a),s*(.008+.021*(1.-cos(a)))};
  };
  m.surface(5,22,ribbon,21,[&](double v,double u){return loop(u)+V{.006,.011,-s*.003}*(v-.5);},false);
  m.surface(5,17,ribbon,21,[&](double u,double v){
   return V{.074+.021*v+.012*sin(v*4+s)+.012*(u-.5),-.132-v*(.078+s*.014),
     s*(.012+.012*v+.009*sin(7*v+q)+.015*(u-.5))+sway*v*v};
  },false);
 }
 m.oval({.075,-.129,0},{.012,.012,.014},tint(ribbon,1.2),21,14,8);
 // Small gathered rosette at the side of the crown.
 for(int i=0;i<10;i++){
  double a=tau*i/10;
  V p={-.057,.008,.113};
  auto petal=[&](double u,double v){
   double phi=a+.79*(u-.5),r=.004+.03*v;
   return p+V{cos(phi)*r,sin(phi)*r,.013*sin(pi*v)+.003*cos(7*u)+.0013*sin(a*4)};
  };
  m.surface(5,8,tint(ribbon,.872+.371*rand01(i+21)),21,petal,false);
 }
}
inline void hat(Mesh&m,C felt,double ht,double w,bool straw,double q){
 double lip=straw?.0054:.0032;
 auto brim=[&](double u,double v){
  double a=tau*u,side=sin(a),front=cos(a);
  double edge=.008-.014*cos(2*a+.041*q)+.0043*sin(3*a+q)+.0038*sin(a+.43*q);
  double wrinkle=.0027*cos(8*a+q)+.0019*sin(11*a-q);
  return V{(.09+v*(w-.088)+.002*front)*front,
    v*v*edge*(straw?.84:1.)+.0027*sin(4*v)+v*.29*wrinkle,
    (.078+v*(w-.089)+wrinkle*v)*side};
 };
 m.surface(63,9,felt,21,brim);
 m.sweep(66,lip,tint(felt,.767),21,[&](double u){return brim(u,1);},6,Y);
 auto hat=[&](double u,double v){
  double a=tau*u,side=sin(a),front=cos(a);
  double flare=(straw?-.011*v:.0069*cos(tau*v))+.00121*sin(5*a+q);
  double crown=.0048*smooth((v-.91)/.09);
  return V{-.009*v+(.096+flare-crown)*front,
    ht*v+.0014*v*cos(3*a+q)-.0049*smooth((v-.966)/.034),
    (.082+flare-crown)*side};
 };
 m.surface(54,16,felt,21,hat,true,true);
 C band=straw?0x65412b:0x302923;
 m.surface(54,5,band,21,[&](double u,double v){
  return hat(u,.021+.169*v)+V{cos(tau*u),0,sin(tau*u)}*(.003+.00135*cos(2*pi*v));
 });
 m.sweep(53,.0023,tint(felt,1.154),21,[&](double u){return hat(u,.988);},5,Y);
 if(straw)for(int j=0;j<8;j++){
  double v=(j+.63)/8;
  m.sweep(61,.00091,tint(felt,.87),21,[&](double u){return brim(u,v)+Y*.00037;},4,Y);
 }
}
}
