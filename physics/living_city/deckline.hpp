#pragma once
#include "mesh.hpp"
namespace deckline {
constexpr double released=27.36;
constexpr double floorY=7.627;
constexpr double wire=.012;
constexpr int loops=6,per=34,N=loops*per+1,Hz=180,frames=2*Hz;
using Chain=array<V,N>;
struct Bearer{double x,z,d,walk;};
inline Bearer walk(double t){
 double u=sat((t-25.382)/3.711);
 auto area=[](double v){return v<=.18?v*v/.36:v-.09;};
 double d=2.744*(u<.5?area(u):.82-area(1-u))/.82;
 return {55.81+d,15.424-.032*d,d,smooth(u/.184)*smooth((1-u)/.184)};
}
inline V hanging(V palm,double t,double u){
 double turn=u*loops,a=tau*turn,h=1-cos(a),s=sin(a);
 double hoist=gestures::cue(t,24.59,32.13,.78,.62);
 double sway=.027*sin(t*3.76-h*.6)+.042*hoist*sin(4.11*t-.51*h);
 // Lay successive turns orthogonal to the loop, opening slightly at the bight.
 V top=palm+V{.0066*(turn-.5*loops),0,.0237*(turn-.5*loops)};
 return top+V{-.154*s+h*sway,-(.283+.018*sin(1.73*turn))*h,
              .052*s+.052*h*cos(t*2.54-.5*h)+.009*sin(4*a+turn)*h};
}
// A single piece of laid line released from the real stamped grip. Integrate
// once per process. All subsequent subframe samples are pure cache reads.
struct Fall{
 vector<Chain> saved;
 struct Link{int i,j;double length,k;};
 vector<Link> links;
 V wrist(double t){
  Mesh temp;V hands[2];
  auto b=walk(t);
  auto l=temp.local(yaw(-.032,{b.x,7.625,b.z}));
  human(temp,{29,LINEN,0xbca686,ochre,1.042},t,b.d,b.walk,0,false,hands,0,0,true);
  return hands[1];
 }
 Fall(){
  constexpr double dt=1./Hz;
  V a=wrist(released),b=wrist(released-dt);
  Chain points,old;
  for(int i=0;i<N;i++){
   double u=i/double(N-1);
   points[i]=hanging(a,released,u);
   old[i]=hanging(b,released-dt,u);
   for(int r:{1,2,4}){
    if(i>=r)links.push_back({i-r,i,(points[i]-points[i-r]).length(),r==1?.973:r==2?.173:.016});
   }
  }
  saved.reserve(frames+1);
  saved.push_back(points);
  for(int step=0;step<frames;step++){
   for(int i=0;i<N;i++){
    V p=points[i],v=(p-old[i])*.994;
    old[i]=p;
    points[i]=p+v-Y*(9.80665*dt*dt);
   }
   for(int pass=0;pass<8;pass++){
    for(size_t e=0;e<links.size();e++){
     auto edge=links[pass%2?links.size()-e-1:e];
     V dx=points[edge.j]-points[edge.i];
     V move=dx*(.5*edge.k*(1-edge.length/max(1e-6,dx.length())));
     points[edge.i]=points[edge.i]+move;
     points[edge.j]=points[edge.j]-move;
    }
    if(pass==2||pass==5||pass==7){
     for(int i=0;i<N;i++)for(int j=i+3;j<N;j++){
      V d=points[j]-points[i];
      double l2=d.dot(d);
      if(l2>=4*wire*wire||l2<1e-12)continue;
      V push=d*(.47*(2*wire/sqrt(l2)-1));
      points[i]=points[i]-push;
      points[j]=points[j]+push;
     }
    }
    for(int i=0;i<N;i++)if(points[i].y<floorY+wire){
     V step=points[i]-old[i];
     V tangent{step.x,0,step.z};
     // Coulomb projection of tangential slip at the deck.
     double inv=.46*(floorY+wire-points[i].y)/max(.00001,tangent.length());
     points[i]=points[i]-tangent*sat(inv);
     points[i].y=floorY+wire;
    }
   }
   saved.push_back(points);
  }
 }
 Chain at(double t)const{
  double q=clamp((t-released)*Hz,0.,double(frames));
  int i=min(int(q),frames-1);
  Chain p;
  for(int j=0;j<N;j++)p[j]=mix(saved[i][j],saved[i+1][j],q-i);
  return p;
 }
};
inline void draw(Mesh&m,V palm,double t){
 Chain p;
 if(t<released){
  for(int i=0;i<N;i++)p[i]=hanging(palm,t,i/double(N-1));
 }else{
  static const Fall fall;
  p=fall.at(t);
 }
 auto at=[&](int i){return p[clamp(i,0,N-1)];};
 auto curve=[&](double u){
  double x=sat(u)*(N-1);int i=min(N-2,int(x));x-=i;
  V a=at(i-1),b=at(i),c=at(i+1),d=at(i+2);
  return b+(c-a+(a*2-b*5+c*4-d+(b*3-c*3+d-a)*x)*x)*(.5*x);
 };
 // Rotation-minimizing transport prevents twisted normals at vertical bends.
 V last=Z;
 int begin=m.verts.size();
 int n=12,k=(N-1)*2;
 for(int i=0;i<=k;i++){
  double u=i/double(k);
  V pos=curve(u),a=(curve(u+.0007)-curve(u-.0007)).unit();
  V b=(last-a*last.dot(a)).unit(),z=b.cross(a);
  last=b;
  for(int j=0;j<n;j++){
   double angle=tau*j/n;
   double r=wire*(1.+.056*sin(3*angle-136*tau*u));
   m.point(pos+(b*cos(angle)+z*sin(angle))*r);
  }
  if(i)for(int j=0;j<n;j++){
   int l=begin+n*(i-1)+j,r=begin+n*(i-1)+(j+1)%n;
   m.quad(l,l+n,r+n,r,tint(0x968364,.861+.221*rand01(j+13*i)),15);
  }
 }
}
}
