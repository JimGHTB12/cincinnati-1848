#pragma once
// Topological scaffolding adapted from module knuckle.hpp, Dec 12.
// Authored locally to keep floating-point pose and control tags stable.
#include <unordered_map>
#include <cassert>
// A single connected control surface, in millimetres in the camera maker's
// frame. Each of four finger rings welds to its neighbour along the web.
// The opposed thumb exits a hole in the thenar side, sharing all 16 edges.
// Fixed face order makes subframe interpolation and rest charts deterministic.
namespace sculpt31 { namespace hand {
using Ring16=array<int,16>;
using Quad=array<int,4>;
struct Node{
 V p,axis;
 double digit;
 Node operator+(const Node& b)const{return {p+b.p,axis+b.axis,digit+b.digit};}
 Node operator*(double k)const{return {p*k,axis*k,digit*k};}
};
struct Surface{
 vector<Node> a;
 vector<Quad> q;
 int add(V p,int digit=-1,double v=120,double angle=0){
  int i=a.size();a.push_back({p,{v,cos(angle),sin(angle)},double(digit)});return i;
 }
 void strip(Ring16 left,Ring16 right){
  for(int i=0;i<16;i++){int j=(i+1)%16;q.push_back({left[i],right[i],right[j],left[j]});}
 }
 // Catmull-Clark for closed quads. The cuff end is closed under the sleeve.
 // Accumulate face averages and edge midpoints separately at extraordinary
 // vertices, so both sides of an interdigital cleft share one limit tangent.
 void refine(){
  struct Edge{int b,c,f,j=-1;};
  const int n=a.size(),m=q.size();
  vector<Node> b(n+m),sum(n);
  vector<int> count(n);
  vector<Quad> around(m);
  vector<Edge> edges;
  unordered_map<uint64_t,int> map;
  map.reserve(2*m);edges.reserve(2*m);
  for(int f=0;f<m;f++){
   auto& k=q[f];
   Node c=(a[k[0]]+a[k[1]]+a[k[2]]+a[k[3]])*.25;
   b[n+f]=c;
   for(int i=0;i<4;i++){
    int e=k[i],h=k[(i+1)%4];
    uint64_t key=uint64_t(min(e,h))<<32|unsigned(max(e,h));
    auto result=map.emplace(key,edges.size());
    int z=result.first->second;
    if(result.second)edges.push_back({e,h,f});
    else{assert(edges[z].j<0&&edges[z].b==h);edges[z].j=f;}
    around[f][i]=n+m+z;
    sum[e]=sum[e]+c+a[e]+a[h];count[e]++;
   }
  }
  for(int i=0;i<n;i++){
   int d=count[i];
   b[i]=d?sum[i]*(1./(d*d))+a[i]*(1.-3./d):a[i];
  }
  for(auto r:edges){
   assert(r.j>=0);
   b.push_back((a[r.b]+a[r.c]+b[n+r.f]+b[n+r.j])*.25);
  }
  vector<Quad> p;p.reserve(4*m);
  for(int f=0;f<m;f++)for(int i=0;i<4;i++)
   p.push_back({q[f][i],around[f][i],n+f,around[f][(i+3)%4]});
  a.swap(b);q.swap(p);
 }
};
inline double bell(double x){return exp(-x*x);}
inline double clamp1(double x){return max(0.,min(1.,x));}
inline double wrap(double a){return atan2(sin(a),cos(a));}
inline V curve(const array<V,6>& p,double v){
 double x=clamp1(v)*5;
 int i=min(4,int(x));double u=x-i;
 V a=p[max(0,i-1)],b=p[i],c=p[i+1],d=p[min(5,i+2)];
 return b+((c-a)+(a*2-b*5+c*4-d+((b-c)*3+d-a)*u)*u)*(.5*u);
}
struct Sculpt{
 Surface s;
 array<Ring16,5> web{};
 // Palm contour. The top/back and palm have 16 samples each and each
 // thenar side has four. A shallow metacarpal arch falls to the little finger.
 void palm(double breath){
  array<int,40> prev{},row{};
  constexpr double lengths[]={72,81,96,111,126,139,150,159,169,179,192,207,220};
  for(int j=0;j<13;j++){
   double x=lengths[j],v=(x-72)/148.,heel=smooth((x-111)/57);
   double W=39.4+2.4*bell((x-96)/28)-10.4*heel+5.4*smooth((x-178)/42);
   double R=14+4.7*bell((x-110)/31)+5.6*heel+6.*smooth((x-177)/43);
   double y=-5-17*v+breath*heel-11*smooth((x-171)/52);
   for(int i=0;i<40;i++){
    // The inner 3x3 of the thumb aperture is absent.
    if(j>1&&j<5&&i>0&&i<4)continue;
    double a=i<=4?(-1.+i*.5):i<20?1:i<=24?1-(i-20)*.5:-1;
    double b=i<4?1.:i<=20?1.-(i-4)*.125:i<24?-1.:-1.+(i-24)*.125;
    double dorsal=max(0.,a),outside=bell((b-.68)/.35),outside2=bell((b+.72)/.38);
    double tendons=pow(dorsal,3)*bell((x-105)/39)*cos((b-.755)*4*pi+v*3);
    double z=-25.-1*v+b*W*sqrt(1-(.27+.23*heel)*a*a);
    double h=y+R*a*sqrt(1-(.38+.18*heel)*b*b)
                 +.91*tendons+2.45*(1.-b*b)-3*outside2*(1-heel)
                 -3.1*outside*(1-dorsal)*bell((x-119)/26);
    if(i<=4&&j<=4){
     h-=4.5*bell((x-103)/27);z+=4.8*bell((x-103)/27);
    }
    row[i]=s.add({x+4.8*outside2*(1-heel)-3.1*outside*(1-heel),h,z});
   }
   if(!j){
    for(int k=0;k<4;k++)for(int l=0;l<=4;l++){
     web[k][2+l]=row[4+k*4+l];web[k][10+l]=row[(36-4*k+l)%40];
    }
    for(int l=0;l<=4;l++){
     web[0][(14+l)%16]=row[l];web[3][6+l]=row[20+l];
    }
    for(int k=0;k<3;k++)for(int i=1;i<4;i++){
     V hi=s.a[web[k][6]].p,lo=s.a[web[k][10]].p;
     V p=mix(hi,lo,i*.25)-X*(4.*sin(i*pi*.25));
     web[k][6+i]=web[k+1][(18-i)%16]=s.add(p);
    }
   }else{
    for(int i=0;i<40;i++){
     if(j>=2&&j<=5&&i<4)continue;
     int h=(i+1)%40;
     s.q.push_back({prev[i],row[i],row[h],prev[h]});
    }
   }
   if(j==1||j==5)for(int i=0;i<=4;i++)web[4][(j==5?14+i:10-i)%16]=row[i];
   if(j>=1&&j<=5){
    web[4][(7-j)%16]=row[4];web[4][9+j]=row[0];
   }
   prev=row;
  }
  int end=s.add({227,-32,-26});
  for(int i=0;i<40;i+=2)s.q.push_back({end,row[(i+2)%40],row[i+1],row[i]});
 }
 void digit(int k,array<V,6> p,double r,bool worker=false){
  bool thumb=k==4;
  Ring16 prev{},row{},baseRow{};
  int tip=s.add(p[0],k,0);
  // Distal half-ellipse. More stations at the free nail edge and cuticle.
  constexpr double stations[]={.005,.013,.026,.044,.065,.087,.108,.13,.151,.17,.19,.21,.235,.26,.283,
   .299,.316,.33,.345,.368,.397,.44,.493,.542,.576,.6,.62,.64,.658,.685,.72,.768,.816,.875,.945,1.};
  for(double v:stations){
   V center=curve(p,v),d=(curve(p,v+.0001)-curve(p,v-.0001)).unit();
   V z=worker&&thumb?((X-Y*.85)-(d*(d.x-.85*d.y))).unit():(Z-d*d.z).unit(),y=z.cross(d);
   double dist=(center-p[0]).length(),cap=sqrt(max(.0001,1.-pow(max(0.,1.-dist/(r*.96)),2)));
   double joint=bell((v-.315)/.053)+1.08*bell((v-.635)/.071);
   double middle=bell((v-.445)/.087);
   double base=r*cap*(.966+.175*v+.078*joint-.044*middle+(thumb?.24:.109)*smooth((v-.65)/.35));
   for(int i=0;i<16;i++){
    double a=tau*i/16,c=cos(a),f=sin(a);
    double nailDir=worker?(thumb?1.42:1.56):(thumb?-.22:.94);
    double nail=bell(wrap(a-nailDir)/.62);
    double pad=bell(wrap(a-nailDir-pi)/1.06);
    double rad=base*(1.+.113*pad*bell((v-.113)/.113)-.073*nail*bell((v-.16)/.107)
      +.024*sin(3*a+.6*k+v*4)-.017*cos(4*a+v));
    V pos=center+z*(rad*c*(thumb?1.02:1.03))+y*(rad*f*(.964-.039*max(0.,f)));
    if(v>.72){
     V end=s.a[web[k][i]].p;
     double t=(v-.72)/.34;
     V origin=s.a[baseRow[i]].p;
     V bow=worker&&thumb?V{0,3.1,2.6}:thumb?V{-3.,.0,11.8}:V{0,.68,.33*(1.-k)};
     pos=mix(origin,end,t)+bow*(4*t*(1-t));
    }
    row[i]=s.add(pos,k,v,a);
   }
   if(v==.72)baseRow=row;
   if(v==stations[0]){
    for(int i=0;i<16;i+=2)s.q.push_back({tip,row[i],row[(i+1)%16],row[(i+2)%16]});
   }else s.strip(prev,row);
   prev=row;
  }
  s.strip(prev,web[k]);
 }
 // Control points from pulp to palm. Motion is staggered across the
 // metacarpal arch. Keep the distal half fixed in the wheel frame under load.
 void pinch(double t,double turn,double breath){
  palm(breath);
  double out=smooth((t-1.82)/.32);
  double freeI=1-smooth((t-.91)/.34), freeT=1-smooth((t-.98)/.28);
  double u=freeI+out, w=freeT+out;
  double indexLift=14*sin(pi*freeI)+13*out;
  double ease=smooth((t-1.185)/.075)*smooth((1.935-t)/.115);
  V pad{-.3, -.84*ease,0};
  digit(0,{V{-9.5,.48+indexLift-6*freeI,1+4*u}+pad,
           V{4.8,-.52+.91*indexLift-2*freeI,1.5*u}+pad,
           V{15.7,.56+.58*indexLift+3*freeI,-.95},
           V{30,4.1+.26*indexLift+4*freeI,-.18},
           V{45,5.61+3*u+.8*turn,2.25},{61,2+breath,4.7}},9.1);
  for(int j=1;j<=3;j++){
   double relax=1-smooth((t-.91-.044*j)/.32)+smooth((t-1.87-.025*j)/.37);
   double a=relax*(1.01-.15*j),sp=3.16*j;
   double z=-19.4*j+(j==3?1.1:0.),h=j*j*.71;
   digit(j,{V{30+sp-18*a,-49+h+1*a,z+1.6-1.4*j*a},
    {23+sp-12*a,-36+h+1*a,z+1.-j*a},
    {22+sp-6*a,-24+.46*h+.5*a,z-.76*j*a},
    {27+sp-2*a,-9.8-.14*h+.25*a,z},
    {41+sp*.89,-3-.54*j+1.3*a,z},{59+.62*sp,-3-1.8*j,z+2.8}},8.64-.66*j);
  }
  // Thenar opposition. The thumb starts adducted, opens under the near
  // lip, then presses, with an independent rebound after unloading.
  double spread=13*sin(pi*freeT)-15*freeT+10*out;
  V thumb{-.86+15*freeT+5*out,-56.9+1.16*ease-spread,1.1+5*w};
  digit(4,{thumb+V{-10.2,.3,0},thumb+V{7.8,-.44,1.95},
      mix(thumb+V{24,.73,3.6},V{37,-56,12},.16),V{44+4*w,-48-.42*spread,14+1.6*w},
      V{59+3*w,-39,21.7},V{72,-30,25}},11.15);
  refine();
 }
 void refine(bool macro=true){
  s.refine();if(macro)s.refine();
  // Seat each metacarpal in its pad. Fair only the proximal closure,
  // preserving the nail folds and joint definition on the distal phalanges.
  vector<V> sum(s.a.size());vector<unsigned> count(s.a.size());
  for(int pass=0;pass<(macro?19:5);pass++){
   fill(sum.begin(),sum.end(),V{});
   for(auto f:s.q)for(int j=0;j<4;j++){
    int id=f[j];sum[id]=sum[id]+s.a[f[(j+1)%4]].p;
    if(!pass)count[id]++;
   }
   for(int i=0;i<int(s.a.size());i++){
    V& p=s.a[i].p;
    double blend=.71*smooth((p.x-46)/19)*smooth((143-p.x)/36);
    if(blend>0.&&count[i])p=mix(p,sum[i]*(1./count[i]),blend);
   }
  }
 }
};
} }
