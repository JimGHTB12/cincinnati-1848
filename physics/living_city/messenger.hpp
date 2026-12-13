#pragma once
#include "people.hpp"
// The guard man at the open south corner of the Embassy. World-space
// metres. The same hand solver feeds the visible hand, line and audio.
namespace messenger {
constexpr double release=19.64,wire=.013;
constexpr int Hz=120,rate=240,per=26,lead=13,N=lead+per*4+per/2+1;
using Chain=array<V,N>;
struct Grip{V hold,cast;};
inline Grip handsAt(double t){
 Mesh temp;V hands[2];
 auto l=temp.local(yaw(pi*.5,{38.857,4.95,18.48}));
 human(temp,{28,LINEN,0xc7b692,umber,1.013},t,0,0,0,false,hands,0,0,true);
 return {hands[0],hands[1]};
}
// A one-handed throw of a wet-laid messenger. Four unequal bights and
// a loose tail. The outgoing end is free of the fist first. The torsional
// lag and angular velocity differ across the fingers. All positions after
// contact with the opening hand ends are from the free rod solve.
struct Pitch {
 double roll=.13,cant=.252,sweep=.65,twist=.81,spin=.34;
 double fan=1.65,radial=1.6,drift=.35;
 double offset=-.09,tail=1.67,bias=.215,flick=.47;
 double memory=.019,decay=.031,open=.047;
};
constexpr double total=7.28587,bridge=.814;
inline void settle(Chain& x);
inline Chain bundle(Grip g,double t,const Pitch&p){
 Chain x;
 const double r=t-release,swing=exp(-pow(r/.181,2));
 const double turnback=smooth((-r-.029)/.241);
 const double roll=p.roll+(-.531-p.roll)*turnback+.051*sin(3.88*r);
 const double cant=p.cant*swing+.049*sin(3.57*r);
 const double speed=.055*tanh(r/.055)*swing;
 const V small{-cos(roll),0,sin(roll)},across{sin(roll),0,cos(roll)};
 const V down=across*sin(cant)-Y*cos(cant);
 const V normal=small.cross(down);
 // Free length is paid out from the palm-side rim of each turn, so
 // adjacent upper bends maintain the width of a finger between cords.
 const double pitch=.0376;
 for(int j=lead;j<=lead+4*per;j++){
  const double turn=(j-lead)/double(per),theta=tau*turn;
  const double f=turn*.25,e=1.-cos(theta);
  const double size=.0081*cos(turn*2.09)+.009*sin(turn*3.76-.8);
  double x0=(.147+size)*sin(theta)+.006*sin(2*theta+.311)*e
       +(.029*sin(turn*1.76+.443)-.021*swing)*e;
  double y0=(.291+.021*sin(turn*2.731+.99)+.023*(f-.5))*e;
  double z0=.0245*e*(f-.5)+.0024*e*sin(turn*2.01);
  x[j]=V{x0,y0,z0+pitch*(turn-1.64)};
 }
 // A hanging end, laid over the outermost bight, peels down the far
 // face of the coil. It does not complete another circular turn.
 V front=x[lead+4*per];
 for(int j=lead+4*per+1;j<N;j++){
  double u=(j-lead-4*per-.5)/13.;
  double bend=.12+p.tail*pow(smooth(u/.646),.76)+.116*sin(5.92*u);
  double side=p.bias*(.42+sin(pi*u))+.173*cos(tau*u);
  V dir={cos(bend)*cos(side),sin(bend)*cos(side),sin(side)};
  double step=.038+.031*smooth(u/.53);
  front=front+dir*step;
  x[j]=front;
 }
 // Keep the physical line length independent of the launch and grip.
 double len=0.;
 for(int j=1+lead;j<N;j++)len+=(x[j]-x[j-1]).length();
 double normalize=(total-bridge)/len;
 for(int j=lead;j<N;j++){
  V q=x[j]*normalize;
  double turn=min(4.,(j-lead)/double(per));
  double f=turn*.25;
  double k=(j>lead+4*per?1.:0.);
  double omega=p.spin+(f-.57)*p.fan+p.offset*sin(3.4*turn)+k*p.flick;
  double yawAngle=p.twist*speed,tilt=(p.sweep+p.radial*(f-.47)+p.drift*cos(3.1*turn))*speed;
  double sa=sin(omega*speed),ca=cos(omega*speed);
  double u=q.x*ca-q.y*sa,v=q.x*sa+q.y*ca;
  double w=v*sin(tilt)+q.z;
  double u1=u*cos(yawAngle)-w*sin(yawAngle);
  double w1=w*cos(yawAngle)+u*sin(yawAngle);
  x[j]=g.cast+small*u1+down*(v*cos(tilt))+normal*w1;
 }
 double arc=0;
 for(int j=lead+1;j<N;j++)arc+=(x[j]-x[j-1]).length();
 for(int j=lead+1;j<N;j++)x[j]=x[lead]+(x[j]-x[lead])*((total-bridge)/arc);
 // Solve the hanging portion to constant arc length. The sag axis is
 // projected off the endpoint chord even through the backward windup.
 V d=x[lead]-g.hold;
 V sag=V{.069,-1.,-.123};
 sag=(sag-d*(sag.dot(d)/max(1.e-6,d.dot(d)))).unit();
 double lo=0.,hi=.53;
 for(int it=0;it<22;it++){
  double m=.5*(lo+hi),len=0.;
  for(int j=0;j<lead;j++){
   double u=(j+.5)/lead;
   len+=(d+sag*(4*m*(1.-2*u))).length();
  }
  if(len>bridge*lead)hi=m;else lo=m;
 }
 for(int j=0;j<lead;j++){
  double u=j/double(lead);
  x[j]=mix(g.hold,x[lead],u)+sag*(4*u*(1-u)*hi);
 }
 settle(x);
 return x;
}
struct Nearest {
 double u,v;
 V d;
 // Exact closest points of two finite centreline edges. Clamping an
 // infinite-line solution independently on each edge is incorrect near
 // endpoints. Re-solve the constrained direction after a clamp.
 Nearest(V p,V a,V q,V b){
  V r=p-q;
  double A=a.dot(a),B=a.dot(b),C=b.dot(b),D=a.dot(r),E=b.dot(r);
  double det=A*C-B*B;
  u=det>1e-14?sat((B*E-C*D)/det):0.;
  v=(B*u+E)/max(1e-14,C);
  if(v<0.){v=0.;u=sat(-D/max(A,1e-14));}
  if(v>1.){v=1.;u=sat((B-D)/max(A,1e-14));}
  d=r+a*u-b*v;
 }
};
struct Contact {
 static constexpr double surface=.0315,skin=.056;
 struct Span {int i,j;};
 struct Box {V lo,hi;int i;};
 vector<Span> candidates;
 void find(const Chain& x){
  Box b[N-1];
  for(int i=0;i<N-1;i++){
   V a=x[i],c=x[i+1];
   b[i]={{min(a.x,c.x),min(a.y,c.y),min(a.z,c.z)},
         {max(a.x,c.x),max(a.y,c.y),max(a.z,c.z)},i};
  }
  sort(b,b+N-1,[](const Box&a,const Box&b){return a.lo.y<b.lo.y;});
  candidates.clear();
  for(int i=0;i<N-1;i++){
   for(int j=i+1;j<N-1&&b[j].lo.y<b[i].hi.y+skin;j++){
    if(abs(b[i].i-b[j].i)<2)continue;
    if(b[i].lo.x>b[j].hi.x+skin||b[j].lo.x>b[i].hi.x+skin||
       b[i].lo.z>b[j].hi.z+skin||b[j].lo.z>b[i].hi.z+skin)continue;
    candidates.push_back({b[i].i,b[j].i});
   }
  }
 }
 double project(Chain &x){
  double worst=0.;
  for(auto [i,j]:candidates){
   Nearest pair(x[i],x[i+1]-x[i],x[j],x[j+1]-x[j]);
   double l2=pair.d.dot(pair.d);
   if(l2>=surface*surface)continue;
   double l=sqrt(l2);
   double a=i?1-pair.u:0.,b=pair.u,c=j?1-pair.v:0.,d=pair.v;
   double e=surface-l;
   V v=pair.d*(e/(max(l,1.e-9)*(a*a+b*b+c*c+d*d)));
   x[i]=x[i]+v*a;x[i+1]=x[i+1]+v*b;
   x[j]=x[j]-v*c;x[j+1]=x[j+1]-v*d;
   worst=max(worst,e);
  }
  return worst;
 }
};
inline void settle(Chain& x){
 Contact hand;
 hand.find(x);
 double span[N];
 for(int i=1;i<N;i++)span[i]=(x[i]-x[i-1]).length();
 // Finite diameter between bights before release. Equal and opposite
 // corrections avoid imparting artificial net momentum at opening.
 for(int pass=0;pass<32;pass++){
  if(pass==4||pass==11)hand.find(x);
  double error=hand.project(x);
  if(error<1e-7&&pass==0)return;
  double drift=0;
  for(int j=1;j<N;j++){
   int i=(pass%2==0?j:N-j);
   V delta=x[i]-x[i-1];
   double len=delta.length(),excess=len-span[i];
   V step=delta*(excess/(len*(i>1?2.:1.)));
   x[i]=x[i]-step;
   if(i>1)x[i-1]=x[i-1]+step;
   drift=max(drift,abs(excess));
  }
  if(drift<.000002&&error<.000002)break;
 }
 hand.project(x);
}
struct Rod{
 Contact self;
 Chain x,old;
 Pitch pitch;
 double len[N]={};
 double invMass[N]={};
 V arrest[4];
 double radiusLimit[N]={};
 void solve(Chain &x){
  V dir[N];double rhs[N],off[N],inv[N];
  for(int i=1;i<N;i++){
   V d=x[i]-x[i-1];double L=max(1.e-7,d.length());
   dir[i]=d*(1/L);
   double k=i==1?0:dir[i].dot(dir[i-1])*invMass[i-1];
   off[i]=k;
   inv[i]=1./(invMass[i]+invMass[i-1]-(i==1?0.:k*k*inv[i-1]));
   rhs[i]=(L-len[i]+(i==1?0:k*rhs[i-1]))*inv[i];
  }
  for(int i=N-1;i>0;i--){
   if(i<N-1)rhs[i]+=off[i+1]*inv[i]*rhs[i+1];
   V step=dir[i]*rhs[i];
   x[i]=x[i]-step*invMass[i];
   if(i>1)x[i-1]=x[i-1]+step*invMass[i-1];
  }
 }
 static constexpr double dt=1./rate;
 explicit Rod(const Pitch&p):pitch(p){
  x=bundle(handsAt(release),release,p);
  old=bundle(handsAt(release-dt),release-dt,p);
  for(int j=1;j<N;j++)len[j]=(x[j]-x[j-1]).length();
  for(int j=1;j<N;j++)invMass[j]=.112/(len[j]+(j+1<N?len[j+1]:0.));
  for(int j=1;j<N-1;j++){
   double L=len[j],R=len[j+1];
   double cs=cos(asin(min(.716,L/.0806))+asin(min(.716,R/.0806)));
   radiusLimit[j]=L*L+R*R+2*L*R*cs;
  }
  for(int j=0;j<4;j++)arrest[j]=x[lead+per*j]-handsAt(release).cast;
 }
 void advance(double t,Grip g){
  Chain acc{};
  for(int j=1;j<N-1;j++){
   V e=x[j]-x[j-1],f=x[j+1]-x[j];
   double a=len[j],b=len[j+1],r=1./(a+b);
   V bend=(f*(1/b)-e*(1/a))*(.5*(a+b));
   V damp=(old[j]*2.-old[j-1]-old[j+1])+(f-e);
   double stiff=min(.067,pitch.memory*pow(.102*r,3));
   V v=bend*stiff+damp*pitch.decay;
   acc[j]=acc[j]+v;
   acc[j-1]=acc[j-1]-v*(b*r);
   acc[j+1]=acc[j+1]-v*(a*r);
  }
  old[0]=x[0];x[0]=g.hold;
  for(int j=1;j<N;j++){
   V p=x[j],v=(p-old[j])*(1/dt);
   old[j]=p;
   double wet=smooth((.021-p.y)/.053);
   // Wet cord entrains the current more rapidly across its tangent.
   // Use both adjacent positions before the Verlet update.
   const V water{-.56,0,-.02};
   v=v*.9998;
   if(wet>0.){
    V tangent=((j+1<N?x[j+1]:p)-old[j-1]).unit();
    V rel=v-water,along=tangent*tangent.dot(rel),across=rel-along;
    v=v-(along*.092+across*min(.38,.174+.023*across.length()))*wet;
   }
   x[j]=p+(v+Y*(dt*9.80665*(1.57*wet-1)))*dt+acc[j];
  }
  self.find(x);
  for(int k=0;k<24;k++){
   solve(x);
   for(int j=1;j<N;j++){
    V &p=x[j];
    if(p.y<4.964&&p.z<19.426){
     if(p.y>4.885&&4.964-p.y<19.426-p.z)p.y=4.964;
     else p.z=19.426;
    }
   }
   // Fitted envelopes for both horns and the cleat stool on EMBASSY.
   for(int j=1;j<N;j++){
    V &p=x[j];
    if(p.y>5.23||p.z>19.17||p.x<39.56||p.x>40.20||p.z<18.83)continue;
    auto fitting=[&](V c,V ext){
     V d=p-c;
     V q=V{abs(d.x),abs(d.y),abs(d.z)}-ext;
     if(q.x<0&&q.y<0&&q.z<0){
      if(q.y>=q.x&&q.y>=q.z&&d.y>=0)p.y=c.y+ext.y;
      else if(q.x>q.z)p.x=c.x+copysign(ext.x,d.x);
      else p.z=c.z+copysign(ext.z,d.z);
     }
    };
    fitting({39.88,4.976,18.995},{.219,.059,.129});
    fitting({39.88,5.059,18.995},{.284,.142,.082});
   }
   // Cap curvature at a centreline radius of at least 1.55 diameters.
   // Project the end chord about each bead. This resists kinks without
   // forcing a preferred bend direction or influencing straight spans.
   for(int j=1;j<N-1;j++){
    double limit=radiusLimit[j];
    V d=x[j+1]-x[j-1];double s=d.dot(d);
    if(s<limit&&s>1.e-12){
     V correction=d*((sqrt(limit/s)-1.)/(invMass[j-1]+invMass[j+1]));
     x[j-1]=x[j-1]-correction*invMass[j-1];
     x[j+1]=x[j+1]+correction*invMass[j+1];
    }
   }
   // As the fingers relax the outer turns fall clear first. The
   // innermost bight remains under the last two fingers for a few
   // hundredths of a second. The grip never returns after release.
   if(t<release+pitch.open)for(int j=0;j<4;j++){
    double end=pitch.open*(1.-.243*j);
    double pressure=smooth((end-(t-release))/.015);
    int idx=lead+per*j;
    x[idx]=mix(x[idx],g.cast+arrest[j],.35*pressure);
   }
   if(self.project(x)<1e-5&&k>=4)break;
  }
 }
};
inline Pitch releasePitch(){return {0.209208564398738, 0.4018331850666931, 1.0735589044926108, -0.757807068671387, 0.8049721040748973, 0.2727565013500276, -1.8257440484784175, -0.19052797758959514, 0.39703320365576106, 1.4321701319321487, 0.23824397975851358, -1.328273227483938, 0.018815253019011338, 0.06260561701167223, 0.02331494014808179};}
#include "entry54.hpp"
struct Flight {
 vector<Chain> frames;
 array<double,N> wet{};

 Flight(){
  Rod rod(releasePitch());
  wet.fill(1.e4);
  frames.reserve(9690);frames.push_back(rod.x);
  for(int tick=1;tick<=int(ceil((60-release)*rate));tick++){
   double t=release+Rod::dt*tick;
   rod.advance(t,handsAt(t));
   // Keep the unprojected state for the next Verlet step. Mesh, fibres,
   // wetting and cast_nodes all read this same constrained trajectory.
   Chain sample=rod.x;
   entrain54(sample,tick);
   // First wetting follows the material along the line. Keep the stain
   // after emergence. No global change to untouched cord at impact.
   for(int i=1;i<N;i++)if(wet[i]>100.&&sample[i].y<.0069){
    double before=frames.back()[i].y,after=sample[i].y;
    wet[i]=t-Rod::dt*sat((.0069-after)/max(1.e-10,before-after));
   }
   frames.push_back(sample);
  }
 }
 Chain at(double t)const{
  double a=clamp((t-release)*rate,0.,double(frames.size()-1));
  int i=min(int(a),int(frames.size())-2);
  Chain p;
  for(int j=0;j<N;j++)p[j]=mix(frames[i][j],frames[i+1][j],a-i);
  return p;
 }
};
inline const Flight& launched(){
 static const Flight series;
 return series;
}
inline Chain positions(Grip grip,double t){
 if(t<release)return bundle(grip,t,releasePitch());
 Chain x=launched().at(t);
 x[0]=grip.hold;
 return x;
}
inline void draw(Mesh&m,V right,V left,double t){
 Chain p=positions({right,left},t);
 auto at=[&](int i){return p[clamp(i,0,N-1)];};
 // The director and river use these same vertices. Subdivide each link once
 // for a continuous silhouette. Transport the frame through the first bend.
 auto curve=[&](double x){
  x=clamp(x,0.,double(N-1));
  int i=min(N-2,int(x));x-=i;
  V a=at(i-1),b=at(i),c=at(i+1),d=at(i+2);
  return b+(c-a+(a*2-b*5+c*4-d+(b*3-c*3+d-a)*x)*x)*(.5*x);
 };
 constexpr int n=12,k=(N-1)*2;
 // Each three-ply ridge projects up to 0.858 mm beyond the solved
 // radius. Under water contact the yarn compresses into the valleys,
 // without changing the simulated centreline or any launch position.
 // Limit both endpoints of every narrow opposing pair of half-links.
 array<double,k+1> relief;relief.fill(1.);
 if(t>release+.96){
  double blended=smooth((t-release-.96)/.22);
  constexpr double proud=wire*.066;
  V knots[k+1];for(int i=0;i<=k;i++)knots[i]=curve(i*.5);
  for(int i=0;i<k;i++)for(int j=i+6;j<k;j++){
   if(min({knots[i].y,knots[i+1].y,knots[j].y,knots[j+1].y})>.031)continue;
   V d=Nearest(knots[i],knots[i+1]-knots[i],knots[j],knots[j+1]-knots[j]).d;
   double q=d.dot(d);
   if(q>=pow(2*(wire+proud)+.0015,2))continue;
   double gap=.5*sqrt(q)-wire-.00005;
   double f=clamp(gap/proud,0.,1.);
   // A curved onset below light contact. Never exceed the physical gap.
   f=f*(.79+.21*f);
   for(int n:{i,j}){
    relief[n]=min(relief[n],f);
    relief[n+1]=min(relief[n+1],f);
   }
  }
  auto mask=relief;
  for(int j=0;j<=k;j++){
   double a=mask[max(0,j-1)],b=mask[min(k,j+1)];
   relief[j]=1.-blended*(1.-min({mask[j],.69+.31*a,.69+.31*b}));
  }
 }
 int begin=m.verts.size();
 V last=Z;
 for(int i=0;i<=k;i++){
  double u=i*.5;
  V pos=curve(u),a=(curve(u+.045)-curve(u-.045)).unit();
  if(abs(last.dot(a))>.999)last=abs(a.x)>.8?Y:X;
  V b=(last-a*last.dot(a)).unit(),z=b.cross(a);
  last=b;
  for(int j=0;j<n;j++){
   double angle=tau*j/n,r=wire*(1.+.066*relief[i]*sin(3*angle-151*tau*i/k));
   m.point(pos+(b*cos(angle)+z*sin(angle))*r);
  }
  double damp=0.;
  if(t>release){
   const auto& wet=launched().wet;
   int j=min(N-2,int(u));
   damp=smooth((t-wet[j])/.062)*(j+1.-u)+smooth((t-wet[j+1])/.062)*(u-j);
  }
  if(i)for(int j=0;j<n;j++){
   int l=begin+n*(i-1)+j,r=begin+n*(i-1)+(j+1)%n;
   m.quad(l,l+n,r+n,r,tint(0xac946d,(.87+.23*rand01(j+i*n))*(1-.41*damp)),15);
  }
 }
 int tip=begin+n*k;
 for(int j=1;j<n-1;j++)m.tri(tip,tip+j,tip+j+1,0x70573b,15);
}
}
