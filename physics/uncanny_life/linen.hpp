#pragma once
// A small closed, unwrapped cloth grid. Integrate a fixed interval of the
// movement before every shutter sample, so samples in either order agree.
// The tucked waistband, yoke and pulley of each brace carry the weight.
namespace life28 {
struct Pullover {
 static constexpr int n=40,m=19,N=n*(m+1);
 struct Node{V rest,p,old,normal;double mobility,along,up,warp,seat;};
 array<Node,N> node;
 static int index(int i,int j){return n*j+(i+n)%n;}
 Pullover(double t,double phase,int id){
  constexpr Ring cut[]={{-.016,.127,.165},{.043,.136,.174},{.07,.146,.186},{.092,.151,.185},
   {.131,.146,.177},{.228,.132,.163},{.31,.137,.173},{.387,.141,.184},
   {.444,.138,.192},{.479,.124,.204},{.506,.109,.203},{.53,.092,.174},
   {.546,.081,.127},{.557,.073,.089},{.566,.068,.068}};
  for(int j=0;j<=m;j++){
   double v=double(j)/m,y=.067+.471*v;
   Ring r=section(cut,y);
   for(int i=0;i<n;i++){
    Node &a=node[index(i,j)];
    double angle=tau*i/n,side=sin(angle),front=cos(angle);
    a.normal={front,0,side};a.rest={r.rx*front,y,r.rz*side};
    double brace=gaussian((abs(side)-.519-.211*v)/.102)*smooth((front+.081)/.42);
    double gather=.0071*sin(9*angle+phase+sin(4*angle)+v*1.138)
                 +.0034*cos(14*angle-2.45*v+.66*phase);
    a.mobility=smooth(v/.14)*smooth((1-v)/.19)*(1-.79*brace);
    a.p=a.old=a.rest+a.normal*(gather*a.mobility);
    a.seat=smooth((abs(side)-.35)/.64)*smooth((v-.149)/.64);
   }
  }
  for(int j=0;j<=m;j++)for(int i=0;i<n;i++){
   Node &a=node[index(i,j)];
   auto length=[&](int x,int z){return (node[index(x,z)].rest-a.rest).length();};
   a.along=length(i+1,j)*1.045;
   if(j<m){a.up=length(i,j+1)*1.032;a.warp=length(i+1,j+1)*1.033;}
  }
  auto constrain=[](Node&a,Node&b,double length,double stiffness){
   V d=b.p-a.p;
   double q=a.mobility+b.mobility;
   if(q<1.e-8)return;
   V correction=d*(stiffness*(1-length/max(d.length(),.0002))/q);
   a.p=a.p+correction*a.mobility;b.p=b.p-correction*b.mobility;
  };
  // A short Verlet simulation with structural and bias constraints. Cloth
  // settles towards the body, then the moving armhole lifts and unloads it.
  constexpr double dt=1./72.;
  for(int step=0;step<25;step++){
   double time=t-(24-step)*dt;
   double arm=id==28?gestures::Action(28,time).heave:
              id==37?gestures::cue(time,35.72,38.84,.72,1.18):sin(time*3.94+phase);
   double toss=id==28?gestures::cue(time,19.21,20.47,.439,.552):0.;
   double gust=sin(4.37*time+phase)+.44*cos(8.21*time+phase);
   for(auto&a:node){
    V p=a.p;
    double gap=(p-a.rest).dot(a.normal);
    double side=a.normal.z;
    V tow=V{.019*arm+.038*toss,.026*arm*side+.029*toss,-.017*arm}*a.seat;
    V acc=V{.91*gust,-9.80665,-1.61-.74*gust}+(tow+a.rest-p)*535.;
    // Body collision over the ribs and under the brace.
    if(gap<-.004)acc=acc-a.normal*(2890.*(gap+.004));
    a.p=p+((p-a.old)*.867+acc*(dt*dt))*a.mobility;
    a.old=p;
   }
   for(int pass=0;pass<3;pass++)for(int k=0;k<N;k++){
    int h=(pass&1)?N-1-k:k,i=h%n,j=h/n;
    Node &a=node[h];
    constrain(a,node[index(i+1,j)],a.along,.55);
    if(j<m){
     constrain(a,node[index(i,j+1)],a.up,.73);
     constrain(a,node[index(i+1,j+1)],a.warp,.176);
    }
   }
  }
 }
 V offset(double a,double h)const{
  double x=fract(a/tau)*n,y=m*sat((h-.067)/.471);
  int i=int(x),j=min(int(y),m-1);
  auto d=[&](int u,int v){const Node& p=node[index(u,v)];return p.p-p.rest;};
  // Cubic interpolation preserves smooth normals at the simulation knots.
  auto interp=[](V a,V b,V c,V d,double u){
   return b+(c-a)*(.5*u)+(a*2-b*5+c*4-d)*(.5*u*u)+(b*3-a-c*3+d)*(.5*u*u*u);
  };
  auto row=[&](int v){v=clamp(v,0,m);return interp(d(i-1,v),d(i,v),d(i+1,v),d(i+2,v),x-i);};
  return interp(row(j-1),row(j),row(j+1),row(j+2),y-j);
 }
};
}
