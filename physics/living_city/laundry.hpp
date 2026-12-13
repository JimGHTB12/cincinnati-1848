#pragma once
#include "mesh.hpp"

// Cloth positions are baked at 24 Hz for stateless random access by the
// director. Verlet integration at 96 Hz, four directional constraint sweeps.
// Distances in metres, cloth surface density in kg/m^2.
namespace laundry {
constexpr int nx=17,ny=12,count=nx*ny,garments=6,fps=24,ns=60*fps+1;
V line(double u){return {193.3+13.4*u,24.25-1.52*u*(1-u),-224.76+.384*u*(1-u)};}
double start(int j){return .161+j*.116+.014*sin(5*j);}
double width(int j){return .04+.057*rand01(124+j);}
double drop(int j){return .48+.549*rand01(57+j);}
struct Link{int a,b;double len,weight;};
struct Cloth{
 V x[count],old[count];
 vector<Link> links;
 double rho;
 Cloth(int j){
  rho=.148+.058*rand01(j+8);
  for(int y=0;y<ny;y++)for(int i=0;i<nx;i++){
   int a=y*nx+i;
   V pin=line(start(j)+width(j)*i/(nx-1));
   x[a]=old[a]=pin-Y*(y*drop(j)/(ny-1))+Z*(.002*y*sin(i*.97+j));
   auto add=[&](int b,double stiffness,double ease){
    double rest=(x[a]-x[b]).length();
    links.push_back({a,b,rest*ease,stiffness});
   };
   if(i>0)add(a-1,.94,1.022);
   if(y>0)add(a-nx,.985,1.);
   if(i>0&&y>0)add(a-nx-1,.37,1.01);
   if(i<nx-1&&y>0)add(a-nx+1,.37,1.01);
   if(i>1)add(a-2,.054,1.);
   if(y>1)add(a-2*nx,.046,1.);
  }
 }
 void step(double t){
  constexpr double h=1./96;
  for(int i=nx;i<count;i++){
   V q=x[i],v=(q-old[i])*(1/h);
   // The gallery shields the fabric and introduces small vortices. Pressure
   // acts normal to the local patch, with lift reversing on the return swing.
   V across=x[i+(i%nx!=nx-1)]-x[i-(i%nx!=0)];
   V down=x[min(i+nx,count-1)]-x[i-nx];
   if(i+nx>=count)down=x[i]-x[i-nx];
   V n=across.cross(down).unit();
   double gust=pow(.5+.5*sin(1.61*t-.371*q.x+.3*sin(.57*t)),5);
   double swirl=sin(5.1*t+.97*q.x+4*q.y)+.54*sin(11*t-7*q.x+9*q.y);
   V wind={-.044+.145*swirl,.089*swirl,.509+.251*swirl+.406*gust};
   double r=(wind-v).dot(n);
   V acc=Y*(-9.80665)+n*(.5*1.2*1.14*r*abs(r)/rho)+(wind-v)*.284;
   old[i]=q;
   x[i]=q+v*(h*.994)+acc*(h*h);
  }
  for(int it=0;it<4;it++)for(size_t j=0;j<links.size();j++){
   Link e=links[it%2?links.size()-1-j:j];bool fixed=e.b<nx;
   V d=x[e.a]-x[e.b];
   V move=d*((1-e.len/max(1e-8,d.length()))*e.weight*(fixed?1.:.5));
   if(e.a>=nx)x[e.a]=x[e.a]-move;
   if(!fixed)x[e.b]=x[e.b]+move;
  }
  for(int i=nx;i<count;i++)if(x[i].y<23.47)x[i].z=max(-224.73,x[i].z);
 }
};
extern "C" void bake(float*stream){
 for(int j=0;j<garments;j++){
  Cloth cloth(j);
  for(int s=-192;s<=5760;s++){
   cloth.step(s/96.);
   if(s<0||s%4)continue;
   for(int i=0;i<count;i++){
    int k=((s/4*garments+j)*count+i)*3;
    V p=cloth.x[i];stream[k]=p.x;stream[k+1]=p.y;stream[k+2]=p.z;
   }
  }
 }
}
V sample(const double*p,double u,double v){
 double x=sat(u)*(nx-1),y=sat(v)*(ny-1);
 int i=min(nx-2,int(x)),j=min(ny-2,int(y));
 auto at=[&](int dx,int dy){auto a=p+3*((j+dy)*nx+i+dx);return V{a[0],a[1],a[2]};};
 return mix(mix(at(0,0),at(1,0),x-i),mix(at(0,1),at(1,1),x-i),y-j);
}
}
