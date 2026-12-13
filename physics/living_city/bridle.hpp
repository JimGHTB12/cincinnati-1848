#pragma once
#include "ironwork.hpp"
#include "foundry.hpp"
namespace tack08 {
// The fixed pivot stays on the jaw. An open cheek plate bears on a short
// chain. The small motion of its lower swivel takes the initial rein load.
struct Bridle{
 V pivot,x,y,z;
 double t,slack;
 int s;
 Bridle(Basis head,V bit,int side,double now,double load):pivot(bit),x(head.i),y(head.j),z(head.k*side),t(now),slack(load),s(side){}
 V point(double a,double b,double c=0.)const{return pivot+x*a+y*b+z*c;}
 V draw(Mesh&m)const{
  C bronze=0x916d41;
  double angle=.071+.104*slack+.042*sin(5.035*t+.41*s)+.015*cos(2.397*t+.723*s);
  V up=y*cos(angle)+x*sin(angle),ahead=x*cos(angle)-y*sin(angle);
  int base=m.verts.size();
  const auto& die=Pattern::cast();
  // One shared indexed, watertight surface. The mouth pivot rotates
  // around its pin, so the shank bears the rein without stretching.
  for(V a:die.points)m.point(pivot+ahead*a.x+up*a.y+z*(a.z+.00171));
  for(Face f:die.faces){
   if(s<0)swap(f.b,f.c);
   m.tri(base+f.a,base+f.b,base+f.c,0xb18b51,12);
  }
  m.rod(point(0,0,-.031),point(0,0,.002),.0079,0x51473a,5,19);
  V anchor=pivot+up*.0686+z*.00171;
  // Cut strip curls around the shoulder between eyes. The free running
  // face emerges from behind the return. Old inside fold remains dark.
  auto wrap=[&](double u){
   double q=sat(u/.227);
   double roll=pi*q;
   double rise=max(0.,u-.227)/.773;
   V start=anchor+up*(-.0071*sin(roll))-z*(.0073*cos(roll));
   return start+up*(.058*rise)+z*(.0013*sin(pi*rise)+.0012*rise)-x*((.002+.068*sin(angle))*rise);
  };
  auto tab=[&](double a,double u){
   V along=(wrap(sat(u+.001))-wrap(sat(u-.001))).unit();
   V n=ahead.cross(along)*s;
   return wrap(u)+ahead*(.0116*arc(cos(a)))+n*(.00261*arc(sin(a)));
  };
  m.surface(12,34,0x533521,24,[&](double a,double u){return tab(tau*a,u);},true,true);
  for(double side:{-.0085,.0085}){
   for(int j=0;j<9;j++){
    double u=.338+.073*j;
    V p=wrap(u)+ahead*side+z*.00286,q=wrap(u+.049)+ahead*side+z*.00286;
    V edge=ahead*.00044;
    m.patch(p-edge,p+edge,q+edge,q-edge,tint(0xaf8961,.768+.188*rand01(j*73)),22);
   }
  }
  V stud=wrap(.85);
  m.rod(stud+z*.0008,stud+z*.0035,.00269,bronze,12,12);
  m.oval(stud+z*.0035,{.00283,.00281,.00191},bronze,12,12,7);
  // The rein load bears on the inner rim of the lower pierced eye.
  V bearing=pivot-up*.0819+z*.002;
  m.rod(bearing-ahead*.005,bearing+ahead*.005,.00313,bronze,12,15);
  V outer=bearing+z*.0041;
  // A short curb chain joins the moving cheek to a loop running under
  // the lower jaw. Alternating interlocking links, shortened on take-up.
  V hook=pivot-ahead*.015-up*(-.054)+z*.0032,throat=point(-.078,.032,-.037);
  loop(m,hook,x*.0071,y*.0092,.0017,0x94836a,24);
  auto line=[&](double u){
   double b=sin(pi*u);
   return mix(hook,throat,u)-Y*((.029-.008*slack)*b)+z*(.009*b)+x*(.0023*sin(4.57*t+.654*s)*b);
  };
  for(int j=0;j<12;j++){
   double u=(j+.5)/12.;
   V along=(line(u+.035)-line(u-.035)).unit(),side=along.cross(z).unit(),out=side.cross(along);
   double turn=.17+(j%2)*1.52+.21*sin(3.3*u+t);
   V across=side*cos(turn)+out*sin(turn);
   closed(m,[&](double a){return line(u)+along*(.00654*cos(tau*a))+across*(.00459*sin(tau*a));},
          along.cross(across),.00163,j%3?0x6b5d4d:0x554939,5,19,9);
  }
  m.sweep(18,.0033,0x4b4336,5,[&](double u){
   return mix(throat,point(-.103,.029,-.121),u)-y*(.006*sin(pi*u))-x*(.015*sin(.5*pi*u));
  },7,y);
  return outer;
 }
};
}
