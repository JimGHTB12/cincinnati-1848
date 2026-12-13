#pragma once
// A folded, near-isometric parameterization for a closed bare hand. Solve
// once at the loaded pose. No chart cuts, extra vertices or animated seeds.
// Each face sees the closest 2D orthogonal map of its 3D rest triangle.
// Reflections are allowed across the back and palm, which share vertices.
namespace life28 {
struct Pair28{
 double x=0,y=0;
 Pair28 operator+(Pair28 a)const{return {x+a.x,y+a.y};}
 Pair28 operator-(Pair28 a)const{return {x-a.x,y-a.y};}
 Pair28 operator*(double s)const{return {x*s,y*s};}
 double dot(Pair28 d)const{return x*d.x+y*d.y;}
};
struct Element {
 int i,j,k;
 Pair28 b,c;
 double w[3];
};
struct Link28{int i,j;double w;};
inline void dermis(int n,const Point* points,int nf,const Face* faces,const uint8_t* kinds,float* uv){
 using P=Pair28;
 vector<P> initial(n),x(n),rhs(n),p(n),r(n),z(n),Ap(n);
 vector<Element> tri;
 vector<Link28> links;
 vector<double> diagonal(n);
 for(int i=0;i<n;i++)initial[i]=x[i]={uv[i*2]-16.,uv[i*2+1]};
 for(int l=0;l<nf;l++){
  if(kinds[l]!=14)continue;
  auto [i,j,k]=faces[l];
  if(abs(initial[i].x)>.6||abs(initial[j].x)>.6||abs(initial[k].x)>.6)continue;
  V a=points[i],b=V(points[j])-a,c=V(points[k])-a;
  double d=b.length(),area=b.cross(c).length();
  if(d<1e-10||area<1e-15)continue;
  V e=b-c;
  auto weight=[&](V edge){return clamp(area/edge.dot(edge),.12,4.5);};
  Element item={i,j,k,{d,0},{b.dot(c)/d,area/d},{weight(b),weight(e),weight(c)}};
  tri.push_back(item);
  auto add=[&](int s,int t,double w){
   links.push_back({s,t,w});diagonal[s]+=w;diagonal[t]+=w;
  };
  add(i,j,item.w[0]);add(j,k,item.w[1]);add(k,i,item.w[2]);
 }
 // Regularize the global nullspace, softly preserving the authored scale.
 constexpr double lambda=.00042;
 auto apply=[&](const vector<P>& y){
  for(int i=0;i<n;i++)Ap[i]=y[i]*(lambda*diagonal[i]);
  for(auto e:links){
   P d=(y[e.i]-y[e.j])*e.w;
   Ap[e.i]=Ap[e.i]+d;Ap[e.j]=Ap[e.j]-d;
  }
 };
 auto dot=[&](const vector<P>& a,const vector<P>& b){
  double s=0;
  for(int i=0;i<n;i++)s+=a[i].dot(b[i]);
  return s;
 };
 for(int it=0;it<9;it++){
  for(int i=0;i<n;i++)rhs[i]=initial[i]*(lambda*diagonal[i]);
  for(const auto& e:tri){
   auto [i,j,k,b,c,w]=e;
   P u=x[j]-x[i],v=x[k]-x[i];
   double sign=u.x*v.y-u.y*v.x<0?-1.:1.;
   P A=u*w[0]+(u-v)*w[1],B=v*w[2]+(v-u)*w[1];
   P first=A*b.x+B*c.x,second=B*(c.y*sign);
   double cs=first.x+second.y,sn=first.y-second.x;
   double inv=1./max(1e-18,hypot(cs,sn));
   cs*=inv;sn*=inv;
   auto target=[&](int i,int j,P p,double weight){
    P desired=P{p.x*cs-p.y*sign*sn,p.x*sn+p.y*sign*cs}*weight;
    rhs[i]=rhs[i]-desired;rhs[j]=rhs[j]+desired;
   };
   target(i,j,b,w[0]);target(j,k,c-b,w[1]);target(i,k,c,w[2]);
  }
  apply(x);
  for(int i=0;i<n;i++){
   r[i]=rhs[i]-Ap[i];p[i]=z[i]=r[i]*(1./max(diagonal[i],1.e-9));
  }
  double rz=dot(r,z);
  for(int step=0;step<28&&rz>1e-21;step++){
   apply(p);
   double advance=rz/max(1.e-24,dot(p,Ap));
   for(int i=0;i<n;i++){
    x[i]=x[i]+p[i]*advance;
    r[i]=r[i]-Ap[i]*advance;
    z[i]=r[i]*(1./max(diagonal[i],1.e-9));
   }
   double next=dot(r,z);
   for(int i=0;i<n;i++)p[i]=z[i]+p[i]*(next/rz);
   rz=next;
  }
 }
 for(int i=0;i<n;i++)if(diagonal[i]>0){uv[i*2]=16.+x[i].x;uv[i*2+1]=x[i].y;}
}
}
