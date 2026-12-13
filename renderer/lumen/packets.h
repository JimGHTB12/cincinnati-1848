#pragma once
#include "geom.h"
void stave(V p,float r,float h,M m,int n=14){
 float z[]={0,.12f,.32f,.51f,.68f,.88f,1};float a[]={.83,.9,.97,1,.97,.9,.83};
 for(int i=0;i<n;i++){
 V u=pol(tau*i/n)*r,v=pol(tau*(i+.975)/n)*r; M c=var(m,.86,1.08);
 for(int j=0;j<6;j++)quad(p+u*a[j]+Z*(h*z[j]),p+v*a[j]+Z*(h*z[j]),p+v*a[j+1]+Z*(h*z[j+1]),p+u*a[j+1]+Z*(h*z[j+1]),c);}
 rod(p,p+Z*h,r*.826,var(m),n);
 for(int j:{0,1,2,4,5,6}){float b=.04+.92*z[j];rod(p+Z*(h*b-.018),p+Z*(h*b+.018),r*(a[j]+.031f),var(iron),n,-1,false);}
}
void crate(V p,V s,M m){
 box(p+Z*(s.z/2),s,m);
 for(float i:{-.5f,.5f}){
 for(float j:{-.5f,.5f})box(p+V(i*s.x,j*s.y,s.z/2),{.078,.078,s.z},var(m));
 for(float j:{.05f,s.z-.05f})box(p+V(0,i*s.y,j),{s.x,.05,.092},var(m));
 beam(p+V(-s.x*.46,i*(s.y+.045),.06),p+V(s.x*.46,i*(s.y+.045),s.z-.06),.033,.09,var(m));}
}
void coil(V p,float r,int loops){
 for(int i=0;i<loops;i++)ring(p+Z*(.034f*i),X*(r+R(-.01,.01)),Y*(r*.78),.022,var(rope),20);
}
void post(V a,float h,M m,float r=.11){
 rod(a,a+Z*h,r,m,12);rod(a+Z*(h-.08),a+Z*h,r*1.25,m,12);rod(a,a+Z*.055,r*1.34,m,12);
}
void packet(string name,string top,int idx){
 bool star=idx==0;int detail=abs(idx)<=1?1:0;
 M paint=idx%3==0?white:var(white,.85,.99), trim=pick<M>({red,M(0x374942,PAINT),dark,black}),pl= M(0x9d805e,PLANK);
 if(star)trim=M(0x4a2922,PAINT);
 const float wheel=-12.8;
 // Carvel planking, swept bow, broad counter and projecting guards.
 auto hull=[](float f,float t){
 float b=sat((f-9)/18),a=sat((-f-19)/8);
 float w=4.52*(1-powf(b,1.78))*(1-.49f*powf(a,3.1))*(.7+.30*sqrtf(t));
 return V(f-(1-t)*(b*2+a*(-1.4f)),w,-1.42f+2.51f*t+.46f*b*b+.12f*a*a);};
 int N=96;for(float side:{-1.f,1.f}){
 V refl(1,side,1);
 for(int k=0;k<N;k++){
 float x=-27+54.f*k/N,y=-27+54.f*(k+1)/N;V a=hull(x,1)*refl,b=hull(y,1)*refl;
 for(int j=0;j<14;j++){
 float l=j/14.f,h=(j+1)/14.f;M m=j<9?M(0x3c3022,TIMBER):j==12?trim:paint;
 quad(hull(x,l)*refl,hull(y,l)*refl,hull(y,h)*refl,hull(x,h)*refl,{tint(m.c,.96+.065*rnd(j)),m.k});
 }
 V c=a+Y*(side*min(.94f,a.y*side*.55f)),d=b+Y*(side*min(.94f,b.y*side*.55f));
 quad(V(a.x,0,a.z),V(b.x,0,b.z),d,c,pl);
 for(int j=0;j<3;j++)quad(c-Z*(.092*j),d-Z*(.092*j),d-Z*(.092*(j+1)),c-Z*(.092*(j+1)),j==0?dark:j==1?paint:trim);
 if(k%3==0)beam(a-Z*.62,c-Z*.22,.13,.13,dark);
 }
 }
 bx(-26.94,0,.44,.12,4.55,1.51,paint);
 bx(-3,0,1.11,36,10.6,.12,pl);
 // lower freight space with exposed beams, boilers, split cordwood and freight
 bx(-15.5,0,2.84,17,8.4,3.36,paint);
 bx(-3.5,0,2.59,6.9,4.6,2.88,dark);
 for(float i:{-1.f,1.f}){
 for(int j=0;j<14;j++)bx(-23.6+1.22*j,4.211*i,2.86,.53,.04,.95,j%4?glass:dark);
 for(int j=0;j<4;j++){
 V a(2,(-1.5f+j)*1.12,2.09);rod(a,a+X*10,.53,black,16);rod(a+X*10,a+X*10.27,.47,iron,16);
 }
 for(int k=0;k<21;k++){
 float x=-22+k*2.02;
 bx(x,i*4.76,2.9,.132,.133,3.65,k%3?dark:trim);
 bx(x,0,4.55,.16,11,.22,oak);
 for(float s:{-1.f,1.f})beam({x,i*4.76,3.91},{x+s*.68f,i*4.76,4.57},.115,.11,wood);
 }
 for(int j=0;j<20;j++){
 float x=R(-4.6,16),y=R(2.9,4)*i;
 if(j<8)crate({x,y,1.18},{.92,.72,R(.6,1.1)},var(oak));else stave({x,y,1.18},R(.28,.38),R(.75,1.06),var(wood),10);
 }
 for(int j=0;j<75;j++){
 float x=5.5+j%15*.19,y=i*3.98,z=1.3+j/15*.176;
 rod({x,y,z},{x+R(-.03,.03),y+i*R(.68,.96),z},R(.084,.11),var(wood,.76,1.48),6);}
 }
 for(int j=0;j<10;j++)bx(13.5+.305*j,-2.7,1.29+j*.345,.328,1.22,.114,wood);
 for(float s:{-1.f,1.f}){
 V a(13.5,-2.7+s*.61,1.28),b=a+V(3.05,0,3.42);beam(a,b,.12,.16,dark);rod(a+Z,b+Z,.049,paint);
 for(int j=0;j<10;j++){V p=mix(a,b,j*.1);rod(p,p+Z,.024,paint);}
 }
 // Round transom galleries, guard rails and cap strips wrap both decks.
 vector<V> rim;
 for(int i=0;i<24;i++)rim.push_back({-19.85f+34.1f*i/24,-5.37,0});
 for(int i=0;i<18;i++)rim.push_back(V(14.25,0,0)+pol(-pi/2+pi*i/18)*5.37);
 for(int i=0;i<26;i++)rim.push_back({14.25f-34.1f*i/26,5.37,0});
 for(int i=0;i<18;i++)rim.push_back(V(-19.85,0,0)+pol(pi/2+pi*i/18)*5.37);
 for(int k=0;k<rim.size();k++){
 V a=rim[k],b=rim[(k+1)%rim.size()];
 for(float z:{4.72f,7.77f}){
 tri({-3,0,z},a+Z*z,b+Z*z,pl);
 for(int j=0;j<4;j++)panel(a+Z*(z-j*.085),b-a,-Z*.085,j==0?trim:j==2?dark:paint);
 }
 if(a.x<-17.1||a.x>-8.5){
 for(float h:{.16f,.37f,.59f,.81f,.996f})beam(a+Z*(4.72+h),b+Z*(4.72+h),.065,h>.9?.079:.052,h>.9?trim:paint);
 bx(a.x,a.y,5.22,.084,.084,1.03,paint);
 if(k%2==0){bx(a.x,a.y,6.12,.068,.068,2.85,paint);
 beam(a+Z*6.97,a+unit(b-a)*.48+Z*7.53,.067,.067,paint);}
 }
 if(k%3==0)rod(a+Z*7.77,a+Z*8.13,.025,iron);
 for(float z:{7.96f,8.13f})beam(a+Z*z,b+Z*z,.034,.036,iron);
 }
 bx(-2.86,0,6.06,34.55,7.72,2.76,paint);
 for(int j=0;j<2;j++){
 V p(j?14.35:-20,0,4.72);rod(p,p+Z*2.75,3.85,paint,32);
 for(int k=-5;k<=5;k++){
 float t=k*.272+(j?0:pi);V d=pol(t),u=cross(Z,d);
 block(p+d*3.87+Z*1.61,u*.75,d*.05,Z*1.44,glass);
 for(float z:{.91f,1.63f,2.31f})block(p+d*3.906+Z*z,u*.81,d*.045,Z*.058,paint);
 }}
 for(float s:{-1.f,1.f}){
 for(int j=0;j<23;j++){
 float x=-19.3+j*1.49,y=s*3.91;
 bx(x,y,5.99,1.12,.11,2.53,var(trim));
 bx(x,y+.063*s,6.34,.89,.04,1.55,var(glass,.6,1.27));
 for(float z:{5.54f,6.28f,7.15f})bx(x,y+.1*s,z,.96,.05,.065,paint);
 for(float u:{-.47f,0.f,.47f})bx(x+u,y+.1*s,6.34,.047,.044,1.62,paint);
 bx(x+.63,y+.035*s,6.05,.14,.16,2.76,paint);
 if(j%4==0)bx(x,y+.13*s,6.72,.92,.039,R(.51,1.1),M(0xbdab8b,CLOTH));
 }
 // Housed side wheel, individual paddles, semicircular tympanum
 V p(wheel,s*5.62,3.14);
 rod(p-Y*s*1.11,p+Y*s*1.47,.29,iron,16);
 for(int j=0;j<22;j++){
 float a=j*tau/22;V d(cosf(a),0,sinf(a));
 for(float h:{-.84f,.86f})beam(p+Y*h,p+Y*h+d*3.68,.13,.14,red);
 block(p+d*3.57,Y*1.96,d*.67,cross(Y,d)*.082,wood);
 }
 for(float h:{-.84f,.86f})ring(p+Y*h,X*2.94,Z*2.94,.078,red);
 for(float x:{wheel-6.39f,wheel+6.4f}){
 bx(x,s*5.81,2.8,4.2,2.87,3.33,paint);
 for(float j:{-1.f,1.f}){bx(x+j*1.07,s*7.26,2.99,.56,.036,.97,glass);bx(x+j*1.07,s*7.29,3.47,.73,.08,.076,trim);}
 }
 V cent(wheel,s*7.29,4.13);
 bx(wheel,s*7.26,2.63,8.73,.13,3.02,paint);
 for(int j=0;j<52;j++){
 float a=pi*j/52,b=pi*(j+1)/52;V u=V(cosf(a),0,sinf(a))*4.34,v=V(cosf(b),0,sinf(b))*4.34;
 tri(cent,cent+u,cent+v,paint);
 panel(cent+u,v-u,Y*(-s*3.47),M(0x625949,PLANK));
 beam(cent+u+Y*s*.045,cent+v+Y*s*.045,.142,.145,trim,Y);
 }
 for(float x:{wheel-4.34f,wheel+4.34f})bx(x,s*7.37,2.58,.16,.12,3.18,trim);
 for(float z:{1.15f,2.38f,4.58f})bx(wheel,s*7.382,z,17.06,.108,.089,trim);
 for(int j=0;j<6;j++){
 float x=j==0?wheel-8.52:j==1?wheel+8.52:-5.15+j*4.57;
 float y=s*(j<2?7.43:5.51);
 rod({x,y,.2},{x,y,4.99},.119,dark,10);
 for(float z:{.8f,1.11f,4.48f,4.88f})rod({x,y,z},{x,y,z+.074f},.135,iron);
 }
 }
 // Raised texas, glazed pilot house and flues
 if(idx%3!=1){
 bx(2,0,9.03,10,5.22,2.51,paint);bx(2,0,10.33,10.62,5.83,.19,trim);bx(2,0,10.49,10.73,5.97,.085,paint);
 for(float s:{-1.f,1.f})for(int i=0;i<6;i++){
 float x=-2.1+i*1.62;bx(x,s*2.66,9.04,.81,.073,2.27,trim);bx(x,s*2.7,9.43,.68,.042,1.19,glass);
 bx(x,s*2.76,9.44,.73,.04,.045,paint);bx(x,s*2.76,8.51,.59,.04,.64,wood);
 }
 }
 float base=idx%3==1?7.77:10.54;
 bx(3.72,0,base+.61,3.25,3.25,1.22,paint);
 for(int j=0;j<4;j++){
 Local f(turn({3.72,0,base},j*pi/2));
 for(int k=-2;k<=2;k++){
 bx(k*.64,-1.61,1.97,.59,.033,1.5,glass);bx(k*.64+.31,-1.65,1.97,.053,.071,1.56,paint);}
 bx(0,-1.67,1.22,3.37,.19,.12,trim);
 }
 bx(3.72,0,base+2.82,3.85,3.85,.195,trim);bx(3.72,0,base+2.96,3.94,3.94,.103,paint);
 rod({3.72,0,base+3},{3.72,0,base+4.5f},.051,gold);
 ball({3.72,0,base+4.55f},.131,gold);
 for(float s:{-1.f,1.f}){
 V a(11.4,s*2.56,7.77);float H=idx==0?12.28f:11.47f+.75*sinf(idx*7);
 rod(a,a+Z*H,.641,black,36,.582,false);
 rod(a+Z*(H-1.6),a+Z*H,.567,M(0x101010,IRON),36,-1,false);
 for(int i=0;i<10;i++){V q=a+Z*(H*i/10);rod(q,q+Z*.061,.662-i*.006,iron,32,-1,false);}
 for(float z:{H-.62f,H-.51f,H-.12f,H-.045f})rod(a+Z*z,a+Z*(z+.044),.623,z==H-.51f?gold:iron,32,-1,false);
 for(float x:{-.5f,19.f})line(a+Z*(H-2.8),{x,s*4.37f,7.83},.13,.019,iron);
 rod({-16,s*2,7.74},{-16,s*2,9.84},.102,iron);
 rod({9,s*3.08f,7.74},{9,s*3.08f,13.54},.139,iron);
 for(float x:{-18.f,-7.f})bx(x,s*2.75,8.28,2.33,1.35,1.05,paint);
 // spars and bob stays
 V mast(18.59,s*3.21,1.25),q=mast+V(-.78,0,10.18);
 rod(mast,q,.117,wood,12,.069);
 line(q,{25.14f,s,1.45f},.14,.027,rope);line(q,{-4,s*4,7.94f},.49,.021,iron);
 rod({25,s,1.51},{25,s,2.5},.142,iron);
 post({21.36f,s*2.06f,1.35f},.68,iron,.16);
 if(detail)coil({20.23f,s*2.4f,1.3f},.51,4);
 }
 rod({11.4,-2.56,17.04},{11.4,2.56,17.04},.057,iron);
 rod({25.95,0,1.45},{25.95,0,14.86},.092,wood,12,.047);
 ball({25.95,0,14.9},.121,gold);
 for(int i=0;i<5;i++)bx(22+i*.65,0,1.41+i*.029,.62,2.07,.081,oak);
 rod({-24,0,7.76},{-24,0,13.39},.073,wood,10,.04);
 line({-24,0,13.31},{-7,0,7.86},.71,.018,rope);
}
struct Boat{Mesh model;float x,y,l,b,yaw;string name;};
vector<Boat> fleet;
void moor(float x,float y,string name,string top,int idx,float l=1,float b=1,float yaw=0){
 fleet.push_back({{},x,y,l,b,yaw,name});mesh=&fleet.back().model;
 packet(name,top,idx);mesh=&city;
}
void place(float t){
 int i=0;for(auto& b:fleet){
 float a=t*1.73+i*4.05,h=.022*sin(a)+.013*cos(a*.57),roll=.004*sin(a*.79);
 Frame f=turn({b.x,b.y,h},b.yaw+.00086*sin(.57*a));f.u=f.u*b.l+Z*(.001*cos(a*.6));f.v=f.v*b.b+Z*roll;f.w=unit(cross(f.u,f.v))*b.b;b.model.placement=f;i++;}
}
void packets(){
 moor(-17,-12,"EMBASSY","",0);
 moor(42,-11.8,"COMMERCE","CAR OF",1,1.04,1.02,.027);
 moor(-76,-13.8,"GENL WORTH","PACKET",-1,1,.925,.042);
 moor(-136,-15,"MADISON","",-2,1.06,1.04,.06);
 moor(-198,-14,"MARY","ALICE",-3,1.02,.94,.027);
 moor(-256,-14,"EXPRESS","",-4,.96,.88,-.026);
 moor(-313,-12,"WAYNE","",-5,.98,1.03,.04);
 moor(-379,-13,"PLANET","",-6,1,1.01,.028);
 moor(118,-13,"BROOKLYN","PACKET",2,1,.97,.019);
 moor(176,-12,"","",3,1.05,1.01,.047);
 moor(318,-12,"","",4,1.12,1.04,.016);
 moor(377,-13,"GIBSON","",5,.91,.93,.024);
 place(0);
}
