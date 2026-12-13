#pragma once
// The observer's pulling boat, modelled at full scale including treenails,
// laps, ribs, worn clamp, stem iron, timber cleat and laid hemp painter.
Mesh yawl;
void laid(const vector<V>& knots,float diameter){
 V nor=Z;
 for(int strand=0;strand<3;strand++){
 V prev;float phase=tau*strand/3;
 V u=nor;
 for(int j=1;j<knots.size();j++){
 V a=knots[j-1],b=knots[j],d=unit(b-a);
 if(len(cross(d,u))<.001)u=X;
 V w=unit(cross(d,u));u=unit(cross(w,d));
 int n=ceil(len(a-b)/(diameter*.31));
 for(int k=0;k<=n;k++){
 V q=mix(a,b,float(k)/n)+(u*cosf(phase)+w*sinf(phase))*(diameter*.226);
 if(k||j>1)rod(prev,q,diameter*.265,M(strand==0?0x9b734b:strand==1?0x785734:0xaf8d62,ROPE),6,-1,false);
 prev=q;if(k<n)phase+=tau*len(a-b)/(n*diameter*4.77);
 }
 }}
}
void buildYawl(){
 mesh=&yawl;
 M fir(0x876645,TIMBER),locust(0x745133,TIMBER),oar(0xa8885d,TIMBER),rail(0x493222,TIMBER),wash(0x354141,PAINT);
 auto curve=[](float a,float h,float side){
 float t=a/2.71f;
 float z=-.25f+.744*h+.078*sq(t)+.21*sq(sq(t))*(t>.0f?1:.51f);
 float x=a-.18f*(1-h)*sq(sq(t))*t;
 float y=(.881-.85f*powf(fabsf(t),t>0?2.2f:3.5f))*(.55+.45*sqrtf(h));
 return V(x,y*side,z);};
 int n=96;
 for(float s:{-1.f,1.f}){
 for(int k=0;k<n;k++){
 float a=-2.71+k*5.42/n,b=a+5.42/n;
 for(int j=0;j<9;j++){
 float u=j/9.f,v=(j+1)/9.f;
 V p=curve(a,u,s),q=curve(b,u,s),r=curve(b,v,s),t=curve(a,v,s);
 M m=j>6?wash:fir;V out=Y*(s*.021);
 quad(p+out,q+out,r,t,{tint(m.c,.86+.19*rnd(j*121)),m.k});
 quad(p,q,r-out,t-out,M(tint(fir.c,.8+.23*rnd(j)),TIMBER));
 if(k%6==1)beam(p-Y*(s*.034),t-Y*(s*.034),.047,.066,locust,X);
 }
 V p=curve(a,1,s),q=curve(b,1,s);
 beam(p,q,.132,.073,rail);
 beam(p+Z*.033,q+Z*.033,.108,.024,locust);
 for(float side:{-1.f,1.f})rod(p+Y*(side*.049)+Z*.033,q+Y*(side*.049)+Z*.033,.012,locust,7);
 if(k%3==0){rod(p+Z*.044,p+Z*.05,.008,iron,8);rod(p+Z*.05,p+Z*.051,.003,black);}
 }
 }
 for(float x:{-1.58f,-.07f,1.24f}){
 float width=curve(x,.66,1).y*2;
 bx(x,0,.29,.24,width,.046,oar);
 for(float s:{-.44f,.44f})bx(x,s*width,.25,.31,.083,.1,rail);
 }
 for(int i=0;i<15;i++){
 float x=1.74+.063*i;float w=curve(x,.86,1).y;
 bx(x,0,curve(x,1,1).z-.085,.061,w*2,.047,var(fir));
 }
 beam({2.47,0,-.06},{2.768,0,.855},.114,.109,rail,Y);
 beam({2.529,0,-.06},{2.823,0,.84},.116,.016,iron,Y);
 for(float y:{-.064f,.064f})rod({2.738,y,.754},{2.738,y*1.09f,.754},.018,iron);
 bx(2.08,0,.603,.24,.104,.12,rail);
 for(float x:{1.98f,2.17f})rod({x,0,.61},{x,0,.718},.039,iron,14);
 rod({1.825,0,.72},{2.323,0,.72},.039,iron,18,.035);
 vector<V> points;
 for(int i=0;i<300;i++){
 float a=i*.107;float b=.19+.035*cosf(a/3)+.023*sinf(a/5);
 points.push_back(V(1.804+b*cosf(a),.71*b*sinf(a),.49+.00055*i+.039*cosf(a)));
 }
 for(int j=0;j<180;j++){
 float a=j*.115;
 points.push_back(V(2.08+.171*cosf(a),.088*sinf(a),.614+.00051*j));}
 points.insert(points.end(),{{2.45,-.087,.74},{2.66,-.096,.771},{2.76,-.094,.766},{2.84,-.09,.736},{2.89,-.106,.701},{2.90,-.11,.63},{2.95,-.14,-.21}});
 // The measured painter and curved strands now come from the paired v8 yawl.
 mesh=&city;
}
#include "yawl_pose.h"
void yawlMotion(Scene &sc){
// Include yawl_pose.h at file scope. Replace body of yawlMotion(Scene& sc).
// yawlPose file already includes .85m offset. Internal axes: East North Up.
// Use this same placement for IAS, all local textures, ropes and moving cargo.
float t=sc.time;
if(t<16.98f || t>=23.f){yawl.placement=turn({0,0,-18});return;}
float v[12];
yawl1848::sample(t,v);
V origin{v[0],v[1],v[2]};
V bow=unit(V{v[3],v[4],v[5]});
V up=unit(cross(bow,V{v[6],v[7],v[8]}));
V port=unit(cross(up,bow));
yawl.placement={origin,bow,port,up};
}
