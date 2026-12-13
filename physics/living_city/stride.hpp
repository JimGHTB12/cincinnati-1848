#pragma once
#include "mesh.hpp"
// Inverse stride map. Heel contacts are positions along a path. Reaching
// one of them is the only thing which advances the stance foot. A change
// of speed or a momentary glance never translates a planted shoe.
namespace stride {
struct Law{
 double q,length,offset,lat,weight,plant;
 bool skirt;
 int person;
 Law(int id,double scale,bool woman):
  q(id*2.39996),length(scale*((woman?1.027:id==37?1.213:1.277)+.038*sin(q))),
  offset(fract(q)+(id==32?.109:0.)),lat(woman?.054:id==37?.087:.067),
  weight(id==37?1.14:woman?.845:1.),plant(woman?.633:id==37?.648:.614),skirt(woman),person(id){}
 double path(double phase)const{
  double drift=.024*sin(1.68*phase+q)+.018*sin(2.876*phase+.63*q)
              +.007*cos(.823*phase+.24*q);
  double x=length*(phase-offset+drift);
  // As the companions listen the steps shorten before the pace drops.
  // Keeping the normal stride through this interval leaves one foot aloft
  // for more than a second. Invert this map at the actual arc distance.
  if(person==32)x-=.663*tanh(x/1.123);
  if(person==31)x-=.287*tanh(x/1.081);
  return x;
 }
 double phase(double distance)const{
  double x=distance/length+offset;
  for(int i=0;i<7;i++){
   double g=(path(x+.00008)-path(x-.00008))/.00016;
   x+=clamp((distance-path(x))/g,-.87,.87);
  }
  return x;
 }
 double stance(double at)const{
  return plant+(1.-sat((path(at+1.)-path(at))/length))*.112;
 }
 double reach(double step)const{
  return path(step)+.266*(path(step+1)-path(step));
 }
 struct Plant {V o;double roll,heading,pivot,height;};
 Plant foot(double cycle,int side,double distance,double scale)const{
  double now=cycle+(side>0?.5:0.),p=fract(now),at=cycle-p;
  double stay=stance(at),f=sat((p-stay)/(1.-stay));
  double change=.045*sin(at*2.513+q)+.061*cos(at*1.57);
  double stride=sat((path(at+1.)-path(at))/length);
  double rock=smooth((p-stay+.211)/.25)*smooth((.863-p)/.176);
  double land=smooth((p-.812)/.143)+1.-smooth(p/.087);
  double first=(skirt?.121:.182)*(1.+change)*land;
  double last=(skirt?.445:.566)*(1.-change)*rock;
  double roll=(first-last)*(.463+.537*stride);
  // A delayed forward sweep clears the toes behind the opposite calf.
  double travel=smooth(f)*(.997+.003*f)-.041*pow(sin(tau*f),2)*(1.-f);
  double x=(reach(at)+(reach(at+1.)-reach(at))*travel-distance)/scale;
  double rise=max(0.,sin(pi*f));
  double lift=(.057+.024*cos(pi*f)+.0038*sin(3.84*at+q))*rise*rise*(.33+.67*stride);
  double z=side*(lat+.022*rise*rise+.007*((1.-travel)*sin(1.16*at+q)+travel*sin(1.16*(at+1)+q)));
  if(person==37&&side<0){
   // Step outside the raised crown six strides down the loaded route.
   // Blend the change of track in swing only, keeping the bearing
   // point and all the original heel/toe clocks fixed in stance.
   auto avoid=[](double step){return abs(step-6.)<.1?.053:0.;};
   z-=(1.-travel)*avoid(at)+travel*avoid(at+1.);
  }
  double yaw=(.087+.019*cos(q)+.028*rise*rise)*side;
  return {{x,0,z},roll,yaw,roll<0?.184:-.071,lift};
 }
};
}
