#pragma once
namespace hero {
// Parameterized from lower lip to poll. Both nostril and eye relief are
// carved in (azimuth, height) so the leatherwork can follow the same skin.
struct Poll {
 int id;
 double t;
 double nostril(double a,double y)const{
  double b=(y+.398)/(.026+.002*sin(3.4*t+id));
  double c=(a-.806-.11*b)/(.215+.057*tanh(b));
  return sqrt(b*b+c*c);
 }
 V skin(double angle,double y)const{
  constexpr Ring sections[]={
   {-.51,.023,.029,.085},{-.503,.061,.065,.078},{-.491,.084,.079,.071},
   {-.471,.103,.089,.063},{-.444,.109,.097,.058},{-.408,.112,.099,.059},
   {-.378,.106,.095,.058},{-.346,.097,.082,.054},{-.307,.094,.078,.05},
   {-.26,.106,.081,.034},{-.221,.119,.085,.021},{-.19,.132,.089,.008},
   {-.159,.15,.101,-.006},{-.135,.169,.107,-.016},{-.082,.182,.117,-.023},
   {-.026,.182,.124,-.019},{.023,.173,.122,-.016},{.064,.157,.113,-.023},
   {.109,.131,.094,-.04},{.145,.092,.076,-.058},{.166,.049,.045,-.064},{.172,.012,.014,-.065}};
  Ring r=section(sections,y);
  double a=acos(clamp(cos(angle),-1.,1.)),s=sin(angle)<0?-1:1;
  double b=nostril(a,y);
  double dr=.011*gaussian((b-1.12)/.34)-.034*gaussian(b/.84);
  dr+=.019*bump((a-1.844)/.55,(y+.094)/.076) // masseter
     -.013*bump((a-1.388)/.253,(y+.163)/.055)
     +.009*bump((a-.93+1.58*(y+.067))/.114,(y+.103)/.099)
     +.009*bump((a-1.016)/.32,(y-.008)/.026)
     -.012*bump((a-1.008)/.219,(y+.022)/.019)
     -.007*bump((a-.452)/.164,(y+.253)/.104)
     +.005*bump((a-.218)/.134,(y+.283)/.12);
  dr-=.009*gaussian((y+.472-.031*smooth((a-.271)/1.43))/.006)*smooth((2.23-a)/.46);
  dr-=.004*gaussian(a/.081)*gaussian((y+.487)/.026);
  return {r.x+(r.rx+dr)*cos(a),y,s*(r.rz+dr)*sin(a)};
 }
 void draw(Mesh&m)const{
  constexpr int n=128,rows=112;
  C fur=coat(id);
  int start=m.faces.size();
  m.surface(n,rows,fur,23,[&](double u,double v){return skin(tau*u,-.51+.682*v);},true,true);
  for(int j=0;j<rows;j++)for(int i=0;i<n;i++){
   double a=(i+.5)*tau/n,y=-.51+.682*(j+.5)/rows;
   double b=acos(cos(a));
   V p=skin(a,y);
   double noise=field(p*77,id);
   C c=tint(fur,.88+.112*noise+.115*cos(a)+.072*field(p*19,id));
   c=blendDye(c,0x352c29,smooth((-.345-y+.029*(noise-.5))/.117));
   c=blendDye(c,0x201a18,smooth((.984-nostril(b,y))/.52));
   if(id==1||id==3){
    double width=.008+.017*gaussian((y+.01)/.061)+.004*sin(42*y)+.008*noise;
    c=blendDye(c,0xcabda5,smooth((width-abs(p.z+.006*sin(27*y)))/.009)*smooth((.08-y)/.04)*smooth((y+.337)/.061)*smooth(cos(a)));
   }
   RGB col{uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};
   m.colors[start+2*(i+n*j)]=m.colors[start+2*(i+n*j)+1]=col;
  }
  for(int s:{-1,1}){
   V out=Z*s;
   auto lip=[&](double u){
    double a=.009+1.96*u;
    return skin(a*s,-.472+.031*smooth((a-.271)/1.43))+V{.006*cos(a),0,s*.006*sin(a)};
   };
   m.sweep(31,.0037,0x1d1917,23,lip,7,Y,.48);
   // Lateral eye, wet limbus, moving lids and short lashes.
   V eye=skin(1.018*s,-.022)+out*.008;
   double blink=1-.975*pow(max(0.,cos(1.49*t+id+.57*sin(.91*t))),258.);
   V axis={.915,0,-.403*s};
   V normal={.403,0,.915*s};
   auto lid=[&](double u,int sign){
    double k=(u-.5)*2;
    return eye+axis*(.029*k)+Y*(sign*.014*blink*sin(pi*u)-.004*k)+normal*(.012*sin(pi*u));
   };
   m.surface(27,9,0x1f1711,6,[&](double u,double v){
    return mix(lid(u,-1),lid(u,1),v)+Y*((v-.5)*.00044)+normal*(.005*sin(pi*u)*sin(pi*v));
   },false);
   for(int d:{-1,1}){
    m.sweep(24,d==1?.004:.0025,tint(fur,.61),23,[&](double u){return lid(u,d);},6,Y,.59);
    m.surface(24,5,tint(fur,.796),23,[&](double u,double v){
     return mix(lid(u,d),skin(s*(1.018-.208*(u-.5)*2),-.022+d*.026-.008*(u-.5)),v)+normal*(.003*sin(pi*v));
    },false);
   }
   for(int j=0;j<17;j++){
    V p=lid((j+.5)/17,1);
    m.patch(p-X*.00061,p+X*.00061,p+normal*.012-Y*.004+X*.00022,p+normal*.012-Y*.004-X*.00022,0x221b15,23);
   }
   // An ear shell with a forward-facing concavity, thick rolled rim and
   // differently timed pinna rotations. The base enters the poll.
   {
    double timing=t*(1.81+.39*s)+id+1.83*s;
    auto place=m.local(pitch(-.217+.169*sin(timing),{-.062,.106,s*.06})*yaw(s*(.31+.56*pow(.5+.5*sin(timing*1.7),5))));
    auto ear=[&](double u,double v){
     double a=tau*u,r=.012*(1-v)+.032*pow(sin(pi*(.127+.863*v)),.78);
     double x=.021*v+.81*r*cos(a)-.043*pow(max(0.,cos(a)),3)*sin(pi*v);
     return V{x,.17*v,r*sin(a)+.037*v*s};
    };
    m.surface(32,21,fur,23,ear,true,true);
    m.surface(13,16,tint(fur,.58),23,[&](double u,double v){
     return ear(.223*(u-.5)*sqrt(sin(pi*(.03+.94*v))),.136+.778*v)+X*.00091;
    },false);
   }
   for(int j=0;j<42;j++){
    double a=.293+1.292*rand01(j+41);
    V base=skin(a*s,-.485+.063*rand01(j+21));
    V dir{cos(a),-.53-rand01(j+3),s*sin(a)};
    V tip=base+dir*(.009+.017*rand01(j+18));
    m.patch(base-Y*.00039,base+Y*.00039,tip+Y*.00006,tip-Y*.00006,tint(fur,1.3),23);
   }
   auto cheek=[&](double u){
    array<V,6> path={V{-.117,.131,.063*s},{-.083,.048,.121*s},{-.038,-.085,.152*s},
      {.025,-.204,.108*s},{.049,-.34,.093*s},{.055,-.432,.121*s}};
    return saddler::through(path,u);
   };
   saddler::strap(m,cheek,.027,out,36,.006);
   saddler::buckle(m,cheek(.535),cheek(.57)-cheek(.51),s,.031);
   m.sweep(32,.0042,0x926d40,12,[&](double u){return V{.055+.032*cos(tau*u),-.432+.032*sin(tau*u),.121*s};},7,Z);
   m.rod({.055,-.432,.091*s},{.055,-.432,.126*s},.009,iron,5,12);
   m.rod(cheek(.234),cheek(.234)+out*.012,.016,0x9a7543,12,14);
   m.oval(cheek(.234)+out*.013,{.009,.009,.003},0xb08855,12,12,6);
  }
  for(double y:{-.325,.066}){
   m.surface(80,6,0x39251b,24,[&](double u,double v){
    double a=tau*u;return skin(a,y+.028*(v-.5)+.008*cos(a))+V{.006*cos(a),0,.006*sin(a)};
   });
   for(int k:{-1,1})m.sweep(66,.0018,0x704f37,24,[&](double u){
    double a=tau*u;return skin(a,y+.014*k+.008*cos(a))+V{.006*cos(a),0,.006*sin(a)};
   },5,Y);
  }
 }
};
}
