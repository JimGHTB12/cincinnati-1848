#pragma once
// A deterministic moving-window XPBD solve. Work in pelvis coordinates, so
// seeking a shutter sample never depends on what frame another thread drew.
namespace hero {
struct FabricGrid {
 struct Edge {int a,b;double length,alpha,lambda;};
 int n,m,w;
 bool loop;
 vector<V> x,prev,guide;
 vector<Edge> edges;
 int index(int i,int j)const{
  return (loop?(i+n)%n:clamp(i,0,n))+w*clamp(j,0,m);
 }
 template<class Cut> FabricGrid(int N,int M,bool closed,Cut cut):
  n(N),m(M),w(N+!closed),loop(closed),x(w*(m+1)){
  for(int j=0;j<=m;j++)for(int i=0;i<w;i++)
   x[index(i,j)]=cut(double(i)/n,double(j)/m);
  prev=guide=x;
  // Equal inverse particle masses, compliance scaled by dt^-2. Cross
  // diagonals resist shear; second-neighbour constraints resist folding.
  for(int j=0;j<=m;j++)for(int i=0;i<w;i++){
   int a=index(i,j);
   auto link=[&](int di,int dj,double compliance,double ease){
    if(j+dj>m||(!loop&&(i+di>n||i+di<0)))return;
    int b=index(i+di,j+dj);
    edges.push_back({a,b,(x[a]-x[b]).length()*ease,compliance*96*96,0});
   };
   link(1,0,1.3e-6,1.016);link(0,1,9e-7,1.003);
   link(1,1,4e-5,1.006);link(-1,1,4e-5,1.006);
   link(2,0,.0018,1);link(0,2,.0012,1);
  }
 }
 template<class Obstacle> void drape(double time,double phase,double walk,double seed,Obstacle collide){
  constexpr double dt=1./96.;
  vector<V> tether(x.size());
  for(int step=0;step<16;step++){
   double h=(step-15)*dt,t=time+h,a=phase+h*5.93;
   double gust=1.73*sin(2.26*t+seed)+.84*sin(4.36*t+.37*seed);
   for(int j=1;j<=m;j++)for(int i=0;i<w;i++){
    int k=index(i,j);double v=double(j)/m;
    V p=x[k],g=guide[k];
    V force={gust-3.46*walk+2.19*walk*sin(a+g.z*7),-9.81+1.58*walk*cos(2*a),
            1.13*sin(3.31*t+seed+g.y*6)+1.14*walk*cos(a)};
    x[k]=p+(p-prev[k])*.947+force*(dt*dt);
    prev[k]=p;
    tether[k]=g+V{.012*walk*sin(a+4*g.z),0,.014*walk*cos(a)}*(v*v);
   }
   for(auto &e:edges)e.lambda=0;
   for(int pass=0;pass<4;pass++){
    for(auto &e:edges){
     V d=x[e.a]-x[e.b];double l=d.length();
     if(l<1e-10)continue;
     double wa=e.a>=w,wb=e.b>=w;
     double dl=(e.length-l-e.alpha*e.lambda)/(wa+wb+e.alpha);
     e.lambda+=dl;
     V corr=d*(dl/l);
     x[e.a]=x[e.a]+corr*wa;x[e.b]=x[e.b]-corr*wb;
    }
    for(int j=1;j<=m;j++)for(int i=0;i<w;i++){
     int k=index(i,j);double v=double(j)/m;
     x[k]=mix(x[k],tether[k],.013+.085*pow(1-v,3));
     collide(x[k],guide[k],v,a);
    }
   }
  }
 }
 V operator()(double u,double v)const{
  double a=n*sat(u),b=m*sat(v);
  int i=min(n-1,int(a)),j=min(m-1,int(b));a-=i;b-=j;
  auto cubic=[](V p,V q,V r,V s,double f){
   return q+(r-p+((p*2-q*5+r*4-s)+(q*3-r*3+s-p)*f)*f)*(.5*f);
  };
  auto row=[&](int y){
   return cubic(x[index(i-1,y)],x[index(i,y)],x[index(i+1,y)],x[index(i+2,y)],a);
  };
  return cubic(row(j-1),row(j),row(j+1),row(j+2),b);
 }
};
inline void ellipseStop(V &p,double rx,double rz,double x0,double z0){
 double dx=(p.x-x0)/rx,dz=(p.z-z0)/rz,d=sqrt(dx*dx+dz*dz);
 if(d<1&&d>1e-7){p.x=x0+rx*dx/d;p.z=z0+rz*dz/d;}
}
}
