#pragma once
// Local muzzle relief, keratin, hide and bridle. Coordinates follow the
// existing poll and pastern rigs. No displacement at the iron/ground interface.
namespace sculpt31 {
constexpr double leatherRough=.662166622,leatherHeight=.1064661063;
inline double bell31(double x){return exp(-x*x);}
inline V muzzle(V p,double a,double y,int id,double t){
 double x=acos(clamp(cos(a),-1.,1.));
 double breathe=sin(2.4*t+.37*sin(5.1*t)+.61*id);
 double flare=.0032*breathe*bell31((x-.872)/.28)*bell31((y+.403)/.028);
 double lip=y+.476-.03*smooth((x-.213)/1.53);
 double dr=.0041*bell31((lip-.012)/.012)-.0033*bell31(lip/.0052)
     +.00121*sin(x*31+id+y*55)*bell31((y+.485)/.024)
     +.0027*bell31((x-1.46+1.3*(y+.27))/.074)*bell31((y+.262)/.103);
 double win=bell31((y+.435)/.089);
 return p+V{cos(a),0,sin(a)}*(dr+flare+.0008*win*sin(a*67+y*198)*sin(a*9-y*172));
}
template<class Poll>
inline void vibrissae(Mesh&m,const Poll& poll,int s){
 for(int j=0;j<96;j++){
  double r=rand01(j+109+19*s),d=rand01(j+167-37*s),w=rand01(71+j);
  double a=.15+1.61*r,y=-.495+.061*d+.008*sin(a*3.6);
  V start=poll.skin(a*s,y),radial{cos(a),0,s*sin(a)};
  V across=radial.cross(Y).unit();
  V dir=(radial*(.78+.35*w)+Y*(-.17-.69*d)+across*(.64*(w-.5))).unit();
  double len=.010+.041*pow(w,1.7);
  C col=tint(j%5?0x453b32:0xac9b83,.71+.48*r);
  int b=m.verts.size();
  for(int k=0;k<6;k++){
   double u=k*.2;
   V P=start+dir*(u*len)+Y*(-.39*len*u*u)+across*(.0051*sin(u*2.37+r*3)*u*u);
   V width=across*(.000149-.000114*u);
   m.point(P-width);m.point(P+width);
   if(k)m.quad(b+2*k-2,b+2*k-1,b+2*k+1,b+2*k,col,23);
  }
 }
}
template<class F>
inline void edgework(Mesh&m,F cheek,int side){
 V out=Z*side;
 auto edge=[&](double u,int sign){
  V p=cheek(u),t=(cheek(min(1.,u+.001))-cheek(max(0.,u-.001))).unit();
  V across=out.cross(t).unit();
  return p+across*(sign*.0112)+out*(.0034+.0029*leatherHeight*sin(u*78+sign));
 };
 for(int s:{-1,1}){
  m.sweep(72,.00079,0x604330,24,[&](double u){return edge(u,s);},5,out);
  for(int j=0;j<71;j++){
   double u=(j+.12)/71.;
   m.rod(edge(u,s)+out*.00062,edge(u+.0085,s)+out*.00062,.00032,tint(0x9b7049,.68+.86*(1.-leatherRough)*rand01(j+73*s)),22,4);
  }
 }
 // Dark pressure dimples at the punched tongue settings, with worn rims.
 for(int j=0;j<5;j++){
  double u=.677+j*.035;
  V p=cheek(u)+out*.00351;
  auto local=m.local(vertical(p,out));
  m.loft({{-.0002,.00242,.00212},{.00019,.00272,.0026},{.00043,.00205,.00187}},0x755334,24,14);
  m.oval({0,.00054,0},{.00194,.00012,.00172},0x231811,24,12,5);
 }
}
inline double tendon(V p,double strain,int index){
 double center=p.x-(p.x>0?.65:-.68);
 double side=abs(p.z)-.18;
 double load=.61+.39*strain;
 double cannon=bell31((p.y-.408)/.169),fetlock=bell31((p.y-.203)/.068);
 return (.0028*bell31((center+.069)/.016)-.0023*bell31((center+.04)/.014))*cannon*load
        +(.0048*bell31((abs(side)-.047)/.019)+.0037*bell31((center+.09)/.031))*fetlock
        +.0011*sin(71*p.y+13*index)*bell31((p.y-.286)/.079);
}
}
