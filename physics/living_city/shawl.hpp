#pragma once
namespace cutting {
// A square folded diagonally. The corners fall lower on the chest and
// spine. Fullness is taken up in three pleats between neck and arm.
inline void shawl(Mesh&m,const Person&p,double t,double q,double phase){
 C dye=p.id==39?0x644339:p.id==31?0x926954:p.id==20?0x504137:0x766744;
 C yarn=p.id==31?0xd3ac78:p.id==20?0xa5845b:0xb09261;
 C edge=p.id==31?0x684030:0x422d27;
 auto clothBase=[&](double u,double v){
  double a=tau*u,side=sin(a),front=cos(a);
  double point=1.-sqrt(side*side+.004);
  double extent=.188+(.198-.042*front)*point+.008*side;
  double y=.594-extent*v;
  double flex=.011*side*sin(phase+.4)+.0047*cos(t*3.12+q);
  double h=.594-y;
  double rise=sin(13*a+.52*q)+.46*cos(19*a+.64*h+q);
  double pinch=.0089*tuck((v-.173-.06*sin(a+q))/.048)
          +.0051*tuck((v-.46-.125*sin(a*2+q))/.041)
          +.0073*tuck((v-.747+.119*cos(2*a+.5*q))/.05);
  double r=.0061*rise+.0037*cos(5*a+q+v*3.6)+pinch;
  double rx=.093+.078*smooth(h/.127)+.012*pow(abs(front),3)+r;
  double rz=.096+.174*smooth(h/.118)+.014*smooth(h/.186)+r;
  // Resolve the hollow at the base of the neck, with the cloth touching
  // the high point of the shoulder before passing in front of the arm.
  double shrug=.0088*side*sin(phase-.23)*smooth(v/.34);
  rx+=.023*smooth((y-.496)/.043)*smooth((.584-y)/.047);
  rz+=.057*smooth((y-.482)/.066)*smooth((.6-y)/.052);
  return V{rx*front-.008*sin(pi*v)+.012*front*v*v+flex*v*v,
           y+shrug+.0032*sin(a*8+q+.31*v)*v,rz*side+.006*sin(3.1*t+q)*v*v};
 };
 fifty::Draped dx50(m,3,40,14,true,false,clothBase);
#ifdef BAKE50
 return;
#endif
 auto cloth=[&](double u,double v){return clothBase(u,v)+dx50(u,v);};
 constexpr int n=128,h=36;
 int first=m.faces.size();
 m.surface(n,h,dye,21,cloth);
 fabric(m,n,h,1.616,.362,living_fibres::plain_wool,q,dye);
 for(int j=0;j<h;j++)for(int i=0;i<n;i++){
  int f=first+2*(j*n+i);double a=tau*(i+.5)/n;
  double key=rand01(311*j+13*i+p.id);
  C c=0;
  if(j==4||j==32||j==35)c=edge;
  else if(j==5||j==28||j==30||j==34)c=yarn;
  else if(j>=29&&j<=33)c=(i%6<3)^(j&1)?tint(dye,.858):tint(yarn,.768);
  else if((i+4*j)%17==0||((128-i)+4*j)%17==0)c=tint(dye,.881+.074*cos(a));
  if(!c)continue;
  m.colors[f]=m.colors[f+1]=milliner::colour(tint(c,.915+.16*key));
 }
 auto selvedge=[&](double u){return cloth(u,1);};
 m.sweep(127,.0021,tint(edge,.88),21,selvedge,6,Y);
 // Clustered knotted wool fringe is individually swept. The tips lag the
 // walking shoulders, with shorter motion at the closed front.
 for(int i=0;i<127;i++){
  double u=(i+.58)/127.,a=tau*u,jitter=rand01(11*i+p.id);
  double l=.037+.032*jitter;
  V base=selvedge(u);
  V rad{cos(a),0,sin(a)};
  V tan=rad.cross(Y);
  V knot=base+rad*.005-Y*.012;
  for(int s:{-1,1}){
   m.rod(selvedge(u+.002*s),knot,.0014,tint(yarn,.858),21,4);
   auto strand=[&](double v){
    double wind=.009*sin(t*3.77-4*v+7*a)+.011*sin(phase-1.31+2*a);
    return knot-Y*(l*v)+rad*(.006*v+.004*sin(pi*v)*jitter)+tan*(.006*v*s+.003*sin(7*v+a))+
           V{wind*v*v,0,.004*sin(17*a+t*.62)*v};
   };
   m.sweep(5,.00121,tint(i%4==0?edge:yarn,.681+.29*jitter),21,strand,4,X,.281);
  }
 }
}
inline void skirt(Mesh&m,Person p,V pelvis,double t,double q,double phase,double walk,const hero::StrideLeg* legs){
 int first=m.verts.size(),face=m.faces.size();
 hero::dressSkirt(m,pelvis,p.cloth,t,q,phase,walk,legs);
 // Cloth gathers carried down from the waistband are asymmetric. The outer
 // hem follows the last planted knee later than the rigid point of the hip.
 V o=m.root(pelvis);
 if(p.id!=31)for(int i=first;i<int(m.verts.size());i++){
  V pt=V(m.verts[i])-o;
  double f=1./m.root.j.dot(m.root.j);
  double x=f*pt.dot(m.root.i),y=f*pt.dot(m.root.j),z=f*pt.dot(m.root.k);
  double h=sat((.169-y)/1.044);
  double a=atan2(z,x+.081*h),s=sin(a),c=cos(a);
  double side=gaussian((s+.71)/.197)*max(0.,c),lift=side*(.051+.016*sin(phase))*walk;
  double b=h-.131*cos(2*a+q)-.041*sin(phase+q);
  double r=.0139*tuck((b-.708)/.054)+.0083*tuck((b-.511)/.043)
          +.0093*cos(9*a+.61*sin(3*a+q)+3.36*h)*smooth(h/.323)
          +.017*tuck((a+.887+.19*h)/.076)*smooth(h/.42);
  r+=.0183*sin(phase-.937*s-1.162)*walk*pow(h,1.67)*c;
  double dy=h*lift+.0086*sin(phase+1.17+3*a)*pow(h,2)+.0051*sin(q+7*a+4.34*t)*pow(h,4);
  double gap=.039-y-pelvis.y-dy;
  // Compress the hem approaching the paving without flattening adjacent
  // strands of braid into exactly the same horizontal plane.
  dy+=.387*(gap+sqrt(gap*gap+.000144));
  m.verts[i]=o+pt+m.root.vec({r*c,dy,r*s+.0063*pow(h,3)*sin(phase+1.)});
 }
 // A narrow woven braid above the facing, darkened slightly by road dust.
 constexpr int n=176,rows=49;
 for(int j=0;j<rows;j++)for(int i=0;i<n;i++){
  int idx=face+2*(i+n*j);RGB col=m.colors[idx];
  C base=(C(col.r)<<16)|(C(col.g)<<8)|C(col.b);
  double weight=(j==0||j==3)?.67:j==2?.858:j==4?1.098:1.;
  double a=tau*i/n;
  weight*=.977+.036*cos(17*a+q)+.023*sin(7*a+.117*j);
  if(j<3)weight*=.871+.142*rand01(i*17+j);
  if(p.id==31&&j<5)weight=.90+.1*weight;
  m.colors[idx]=m.colors[idx+1]=milliner::colour(tint(base,weight));
 }
}
}
