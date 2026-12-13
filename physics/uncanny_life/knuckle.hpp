#pragma once
#include <unordered_map>
#include <cassert>
// A single connected control surface, in millimetres in the camera maker's
// frame. Each of four finger rings welds to its neighbour along the web.
// The opposed thumb exits a hole in the thenar side, sharing all 16 edges.
// Fixed face order makes subframe interpolation and rest charts deterministic.
namespace life28 { namespace hand {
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
 V thumbPivot;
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
 void digit(int k,array<V,6> p,double r){
  bool thumb=k==4;
  Ring16 prev{},row{},baseRow{};
  int tip=s.add(p[0],k,0);
  // Distal half-ellipse. More stations at the free nail edge and cuticle.
  constexpr double stations[]={.005,.013,.026,.044,.065,.087,.108,.13,.151,.17,.19,.21,.235,.26,.283,
   .299,.316,.33,.345,.368,.397,.44,.493,.542,.576,.6,.62,.64,.658,.685,.72,.768,.816,.875,.945,1.};
  for(double v:stations){
   V center=curve(p,v),d=(curve(p,v+.0001)-curve(p,v-.0001)).unit();
   V z=(Z-d*d.z).unit(),y=z.cross(d);
   double dist=(center-p[0]).length(),cap=sqrt(max(.0001,1.-pow(max(0.,1.-dist/(r*.96)),2)));
   double joint=bell((v-.315)/.053)+1.08*bell((v-.635)/.071);
   double middle=bell((v-.445)/.087);
   double base=r*cap*(.96+.165*v+.095*joint-.058*middle+(thumb?.235:.092)*smooth((v-.65)/.35));
   for(int i=0;i<16;i++){
    double a=tau*i/16,c=cos(a),f=sin(a);
    double nailDir=thumb?.094:1.15;
    double nail=bell(wrap(a-nailDir)/.62);
    double pad=bell(wrap(a-nailDir-pi)/1.06);
    double rad=base*(1.+.073*pad*bell((v-.113)/.113)-.04*nail*bell((v-.16)/.107)
      +.024*sin(3*a+.6*k+v*4)-.017*cos(4*a+v));
    V pos=center+z*(rad*c*(thumb?1.02:1.03))+y*(rad*f*(.964-.039*max(0.,f)));
    if(v>.72){
     V end=s.a[web[k][i]].p;
     double t=(v-.72)/.34;
     V origin=s.a[baseRow[i]].p;
     V bow=thumb?V{-3.,.0,11.8}:V{0,.68,.33*(1.-k)};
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
 void pose(double t,double open,double slide,double load,double breath,V shift){
  // The index leads before the thumb splays. The MCP joints of the other
  // three fingers close in sequence and respond to increasing pinch force.
  double point=smooth((t-.737)/.422)*smooth((2.383-t)/.371);
  double droop=1.-point;
  palm(breath);

  digit(0,{V{-9,.4-droop*12,droop*3},{5,-.45-droop*8,-.31+droop*1.5},{18.4,.9-droop*3,0},{32,3.3+open+1.6*droop,1.7},
    {46,4.7+2*open+slide,3.6},{61,2+breath,4.7}},8.94);
  for(int j=1;j<=3;j++){
   double curl=smooth((t-.847-.061*j)/.43)*smooth((2.52-t-.081*j)/.38);
   double z=-19.1*j+(j==3?1.:0.),u=4.7*j+4.*open;
   double drift=4.8*(1.-curl)-.77*load+1.12*slide;

   digit(j,{V{31+u-2*drift,-47+2.8*j-drift,z+1},{25+u-drift,-35+1.8*j-drift*.51,z+.4},{24+u-.45*drift,-21.+j,z},
    {28+u,-8-.26*j,z},{40+u,-3-.5*j,z},{59+.68*u,-3-1.9*j,z+2.8}},8.83-.68*j);
  }
  // Roll the lower pad over the acquired tooth. The interphalangeal
  // joint relaxes before the wrist translates to keep the wheel at focus.
  double theta=.289-.463*slide;
  double spread=smooth((t-.777)/.344)*smooth((2.344-t)/.316);
  double grip=smooth((t-1.135)/.125)*smooth((1.972-t)/.152);
  double rad=27.93-.25*load+4.1*(1-grip);
  V pad=V{1.35,-rad*cos(theta),-rad*sin(theta)}-V{1.8,shift.y,shift.z};
  pad=pad+V{10,0,2}*(1-grip);
  pad=mix(V{18,-46,12},pad,spread);
  thumbPivot=pad;
  digit(4,{pad+V{-8.5,0,0},pad+V{8.2,-.4,1.14},
      mix(pad+V{24,1.8,3.4},V{36,-56,12},.26),V{45+7*open,-48-6*open+12*(1-spread),14+.196*pad.z},
      V{59+3*open,-39+5*(1-spread),21.7+.13*pad.z},V{72,-30,25}},11.21);
  s.refine();s.refine();
  // Seat each metacarpal in its pad. Fair only the proximal closure,
  // preserving the nail folds and joint definition on the distal phalanges.
  vector<V> sum(s.a.size());vector<unsigned> count(s.a.size());
  for(int pass=0;pass<19;pass++){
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
