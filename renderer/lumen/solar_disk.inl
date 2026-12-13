#pragma once
// Push the unresolved two-dimensional slope covariance through reflection,
// then integrate over the finite solar disk. Result integrates to pi, as
// required by the irradiance convention used by sunPower.
namespace fetch48 {
RT_DEVICE float contract(V a,V b,V k){
 return a.x*b.x*k.x+(a.x*b.y+a.y*b.x)*k.y+a.y*b.y*k.z;
}
RT_DEVICE float disk(float x,float y,float xx,float xy,float yy){
 constexpr float r=.004643f,r2=r*r;
 float spread=sqrtf(sq(xx-yy)+4*xy*xy);
 float l=fmaxf(0,.5f*(xx+yy+spread)),s=fmaxf(0,.5f*(xx+yy-spread));
 if(sq(x)+sq(y)>sq(r+5.8f*sqrtf(l)))return 0;
 if(l<1.e-13f)return sq(x)+sq(y)<r2?1/r2:0;
 if(s>4*r2){
   // Fourth order accurate through terms quadratic in the disk radius.
   xx+=r2*.25f;yy+=r2*.25f;
   float det=xx*yy-xy*xy;
   return .5f*expf(-.5f*(x*x*yy+y*y*xx-2*x*y*xy)/det)/sqrtf(det);
 }
 // Integrate the narrow direction in normal coordinates, clipping the
 // broad direction analytically with the two intersections of each chord.
 float rot=.5f*atan2f(2*xy,xx-yy);
 float sn=sinf(rot),cs=cosf(rot);
 float u=x*cs+y*sn,v=y*cs-x*sn;
 float a=sqrtf(fmaxf(s,1.e-14f)),b=.7071067812f/sqrtf(l);
 float lo=fmaxf(-5.8f,(v-r)/a),hi=fminf(5.8f,(v+r)/a);
 if(hi<=lo)return 0;
 float mid=.5f*(hi+lo),radius=.5f*(hi-lo),sum=0;
 const float node[]={.1252334085f,.36783149899f,.5873179543f,.7699026742f,.9041172564f,.9815606342f};
 const float weight[]={.2491470458f,.2334925365f,.2031674267f,.1600783285f,.106939326f,.0471753364f};
 #pragma unroll 1
 for(int i=0;i<6;i++){
    #pragma unroll
    for(int sign=-1;sign<=1;sign+=2){
       float z=mid+sign*radius*node[i];
       float cut=sqrtf(fmaxf(0,r2-sq(a*z-v)));
       sum+=weight[i]*expf(-.5f*z*z)*(erff((u+cut)*b)-erff((u-cut)*b));
    }
 }
 return sum*radius*(.1994711402f/r2);
}
RT_DEVICE float solar(V n,V d,V sun,V cov){
 V ray=reflect(d,n);
 if(dot(ray,sun)<=0)return 0;
 float mu=-dot(d,n);
 V a=unit(fabsf(ray.z)>.9f?cross(X,ray):cross(Z,ray)),b=cross(ray,a);
 V h=d+n*(2*mu);
 V j=(a*mu-h*dot(a,n))*(2*n.z),k=(b*mu-h*dot(b,n))*(2*n.z);
 return disk(dot(a,sun),dot(b,sun),contract(j,j,cov),contract(j,k,cov),contract(k,k,cov));
}
}
