#pragma once
// Cassilly's Row. Tiny personal articles remain attached in the actor's
// hand/head coordinates. This is an interpretation of a gathering, not
// evidence that the depicted people had a particular trade or identity.
namespace stationer {
inline void glasses(Mesh&m){
 // Flattened oval wire, two temples, saddle bridge. Leave clear space at
 // the lens so eye rays from the wide shot are never occluded by solids.
 for(int side:{-1,1}){
  m.sweep(24,.00086,0x816446,12,[&](double u){
   double a=tau*u;
   double z=side*(.034+.023*cos(a));
   return V{.098-.009*cos(a)+.002*sin(a),-.003+.0166*sin(a),z};
  },5,X);
  m.cord({{.089,-.003,.057*side},{.076,.001,.068*side},{-.007,.004,.078*side},{-.02,-.021,.079*side}},.00129,0x594633,12,6);
 }
 m.sweep(10,.00108,0x765538,12,[&](double u){
  return V{.106+.004*sin(pi*u),.013*sin(pi*u)-.002,.011*(2*u-1)};
 },6,X);
}
inline void folio(Mesh&m,V hand,double t){
 // A ledger held low in the left hand, with an oatmeal paper block, worn
 // headband, separate boards and rounded spine. Its weight stays below
 // the grip. Local Z points away from the reader.
 auto place=m.local(yaw(2.87,hand)*pitch(-.062+.066*sin(2.71*t)));
 auto page=[](double u,double v,double w){
  return V{.270*(u-.413),.015-.219*v+.003*cos(pi*u),.038*w};
 };
 m.box({.0235,-.0921,0},{.252,.204,.028},0xb79d76,0);
 for(double side:{-.5,.5}){
  auto board=[&](double u,double v){
   V p=page(u,v,side);
   p.z+=side*(.003*sin(pi*v)*sin(pi*u)+.0017*gaussian((u-.122)/.016));
   return p;
  };
  m.surface(28,16,0x603828,24,board,false);
  for(double h:{.067,.102,.917})m.sweep(15,.00139,0x956d43,24,[&](double u){return board(u,h);},5,Z);
  for(double u:{0.,1.})m.sweep(13,.00265,0x38261b,24,[&](double v){return board(u,v);},6,X);
 }
 m.surface(17,14,0x483020,24,[&](double u,double v){
  double a=pi*u;
  return page(0.,v,.5*cos(a))-X*((.018+.0021*pow(cos(6*pi*v),12))*sin(a));
 },false);
}
}
