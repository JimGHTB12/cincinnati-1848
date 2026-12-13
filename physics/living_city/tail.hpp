#pragma once
// Wavy overhairs, fine flyaways and deep, partly matted locks all attach
// to the same dock. A rapidly moving dock drives a progressive bend, first
// outwards, then back across gravity. Do not use vertical billboard fibers.
namespace brush {
constexpr int stations=26;
struct Lock {
 array<V,stations+1> p;
 double seed,angle,fullness,length;
 int key;
 Lock(int id,int i,V body,double t,double theta,double speed,const hide::Limb* limbs){
  key=id*1327+i*463;
  seed=tau*rand01(key+375);angle=2.39996323*i+.61*sin(seed);
  fullness=sqrt((i+.312)/41.);
  double w=rand01(key+64);
  // A graded end. Coarse inner hairs are longer than the wind-whipped
  // surface. The uneven termination also varies with hue and location.
  length=1.395-.365*pow(fullness,3.3)-.183*w+.056*sin(3*angle);
  double dock=2.47*id,rate=3.62+.99*speed;
  double brush=(.069+.026*rand01(key+834))*fullness;
  double curl=.521+.468*rand01(key+37);
  for(int j=0;j<=stations;j++){
   double u=j/double(stations);
   double s=u*length/1.42;
   double delay=.042+.418*s+.061*fullness;
   double f=t-delay;
   double wave=.78*f+.46*sin(.639*t+dock)+dock;
   double lash=.307*pow(.5+.5*cos(wave),8)*sin(6.741*f+.47*dock);
   double turn=angle+.19*sin(seed+4.6*s)+.41*sin(8*s+1.6*angle);
   double ripple=smooth(s/.311)*(.014*sin(19*s+seed+2.22*f)+.009*cos(32*s+5.3*angle-1.61*t));
   double fan=brush*(.53+.791*s+.45*sin(pi*s));
   double side=lash+.079*sin(2.77*f+dock)+.058*speed*cos(theta-rate*delay)+.029*cos(4.11*f+seed);
   double swing=.063*speed*cos(2*theta-.91-5.3*s)+.046*sin(3.243*f+dock+.4*curl);
   V raw=body+V{-.859-.264*(1-exp(-8.4*s))-.037*s-.077*s*s-.242*abs(lash)*s
                   +fan*cos(turn)+s*(swing+.022*sin(2.31*f+angle))+ripple*curl,
                1.503-1.231*pow(s,1.168)+.064*abs(lash)*s+.014*sin(4*turn)*s,
                fan*sin(turn)+s*(side+.052*cos(13.4*s+angle)*curl)+.643*ripple*sin(turn)};
   if(j==0)p[j]=raw;
   else{
    // Project the segment to its inextensible rest length. The first
    // segments support the dock, their curvature carries the switch out.
    V d=raw-p[j-1];
    double seg=(length+.012*sin(3*angle))/stations;
    p[j]=p[j-1]+d.unit()*seg;
    // A lifted hock combs through the lower hairs. Deflect a sliding
    // lock away from the two live cannon bones and fetlocks.
    for(int k:{2,3}){
     V a=limbs[k].fetlock,b=limbs[k].knee;
     V e=b-a,q=a+e*sat((p[j]-a).dot(e)/max(1.e-8,e.dot(e)));
     V off=p[j]-q;
     double r=.066+.028*(1.-u);
     if(off.dot(off)<r*r)p[j]=q+off.unit()*r;
    }
   }
  }
 }
 V at(double f)const{
  f=clamp(f,0.,1.)*stations;
  int i=min(int(f),stations-1);f-=i;
  V a=p[max(0,i-1)],b=p[i],c=p[i+1],d=p[min(i+2,stations)];
  return b+(c-a+(a*2-b*5+c*4-d+(b*3-c*3+d-a)*f)*f)*(.5*f);
 }
};
inline void groom(Mesh&m,V body,int id,double t,double theta,double speed,const hide::Limb* limbs){
 C dye=id==2?0x52483b:id==1?0x231c18:0x2e211a;
 for(int i=0;i<41;i++){
  Lock lock(id,i,body,t,theta,speed,limbs);
  C colour=tint(dye,.613+.662*rand01(lock.key+522));
  auto stem=[&](double u){return lock.at(u);};
  // Lead locks have a rounded cross-section. The secondary fibers fan
  // out and twist around them at independent, noninteger frequencies.
  double r=.0135+.0115*rand01(lock.key+121);
  m.sweep(26,r,colour,23,stem,6,Z,.047);
  constexpr int count=13;
  for(int j=0;j<count;j++){
   int key=lock.key+j*7381;
   double a=lock.angle+2.399963*j;
   double drift=rand01(key+115),w=rand01(key+712),tone=rand01(key+372);
   double reach=.579+.42*pow(w,.51);
   if(j<5)reach=.846+.149*w;
   double spread=(.011+.012*drift)*(j<11?1.:1.919);
   double bend=4.57+18.72*rand01(key+217);
   double amp=.006+.014*rand01(key+57);
   C c=tint(colour,.784+.615*tone);
   int offset=m.verts.size();
   V axis=X*cos(a)+Z*sin(a);
   for(int k=0;k<=23;k++){
    double u=k/23.,s=u*reach;
    V p=lock.at(s),d=(lock.at(s+.0015)-lock.at(s-.0015)).unit();
    axis=(axis-d*axis.dot(d)).unit();
    V b=axis.cross(d);
    double phi=a+.673*sin(bend*s+a)+1.247*s;
    double distance=spread*(.49+.6*s)+amp*sin(bend*s+2.3*a+1.81*t)*s;
    V q=p+(axis*cos(phi)+b*sin(phi))*distance;
    q.z+=.0121*s*s*sin(17.21*s+.711*t+a);
    q.x+=s*s*(.0121*cos(21*s+lock.angle-.768*t)+.026*(drift-.61));
    // Quantized coordinates at the far Kentucky shore resolve down to
    // 61 micrometres. Keep the tapered ribbon resolvable there.
    double radius=(j<5?.00454:j<10?.00151:.000569)*(1.-.962*pow(u,1.6))+.000141;
    V width=(axis*cos(2.71*u)+b*sin(2.71*u))*radius;
    m.point(q-width);m.point(q+width);
    if(k){int index=offset+2*k;
     m.quad(index-2,index-1,index+1,index,tint(c,.893+.082*cos(7*u+lock.seed)+.108*u),23);
    }
   }
  }
 }
}
}
