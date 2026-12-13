#pragma once
#include "horse.hpp"
#include "freight.hpp"

#include "coachwork.hpp"

void driver(Mesh&m,V seat,bool fine,double t,double jitter,V* grips,double brace=0,double roll=0){
 auto l=m.local(yaw(0,seat-Y*(.423-jitter)));
 human(m,{fine?16:19,fine?COACHMAN:LINEN,fine?0x313332u:0xd9d0b9u,olive,1,true,true},t,0,0,0,false,grips,brace,roll);
}
void landau(Mesh&m,double t,double d,double reference){
 double x=-40+d-reference;
 double f=smooth((4.-t)/1.6)+smooth((t-10.)/1.6);
 auto base=m.local({{x,ground(-108)+.011,-108}});
 ride::State state=ride::solve(t,x,m.root.o.y);
 Basis sprung=state.frame();
 V grips[2];
 {
  auto cab=m.local(sprung);
  driver(m,{-2.096,1.435,0},true,t,state.seat,grips,state.brace,state.roll);
  if(socket08::active())return;
  coachwork::passengerBody(m,state,t);
  coachwork::boxSeat(m);
  for(int s:{-1,1})m.beam({-4.126,.811,s*.411},{-1.993,.811,s*.411},.093,.087,coachwork::trim,25);
 }
 for(int j=0;j<2;j++){
  V off{0,-.065*(j-.5)*1.12,(j-.5)*1.12};auto horseRoot=m.local({off});
  horse(m,horsePath(t,d,f,j,-.065),j,grips);
 }
 // Pivoting pole, singletrees, traces, and drawbar. Connect the trace
 // terminals to their respective singletrees on the 6.5 percent grade.
 m.beam({-2.15,.685,0},{.86,1.056,0},.09,.09,0x60402a,25);
 m.rod({.771,1.101,-.836},{.771,.991,.836},.026,0x583e29,25);
 m.rod({-1.621,.842,-.91},{-1.621,.722,.91},.033,0x6a4729,25);
 m.rod({-2.14,.561,0},{-1.621,.782,0},.036,iron,5);
 for(int s:{-1,1}){
  V bar={-1.621,.782-.065*.56*s,.56*s};
  m.rod(bar-Z*.364,bar+Z*.364,.024,0x49352a,25);
  for(int k:{-1,1}){
   V end=bar+Z*(.325*k);
   m.rod(end-Z*.018,end+Z*.018,.029,0x694f34,12,10);
  }
 }
 for(int i=0;i<2;i++){
  double xx=ride::az[i],r=ride::radius[i];
  for(int s:{-1,1}){
   double y=state.hub[i][s>0];
   wheel(m,{xx,y,s*.8},r,d,0x493025,true);
   V low={xx,.035+.846*y+.154*state.hub[i][s<0],s*.555};
   V high=sprung({xx,i?.977:.842,s*.555});
   coachwork::spring(m,low,high,s);
   m.beam(high,sprung({xx,.81,s*.41}),.074,.069,coachwork::trim,25);
  }
  m.rod({xx,state.hub[i][0],-.8},{xx,state.hub[i][1],.8},.046,iron,5,12);
 }
}
void wagon(Mesh&m,double t,const double* d,bool river){
 Path path{t,river?d[3]:0,river?d[4]:0,{}};
 Basis origin=river?yaw(atan2(-.6,.8),{d[0],d[1],d[2]}):Basis{{33,ground(-62)+.012,-62}};
 auto base=m.local(origin);
 for(int i=0;i<4;i++){
  const double*a=d+7+3*i;
  path.hoof[i]=river?V{a[0],a[1],a[2]}:V{(i<2?.65:-.68)+.095*sin(i*4.),-.15*(i%2?.18:-.18),i%2?.18:-.18};
 }
 double h=river?(d[20]+d[23])*.5:0;
 V seat{-2.13,1.372+h,0};
 V grips[2]={m.root({-1.75,1.124,-.62}),m.root({-1.75,1.124,.62})};
 // The footboard top is 406 mm below the seat. Both belong to the
 // same sprung cart, so the soles must not bob independently of it.
 if(river)driver(m,seat,false,t,.017,grips);
 if(socket08::active())return;
 horse(m,path,river?2:3,grips);
 C oak=river?0x62432e:0x845635;
 for(int s:{-1,1}){
  m.beam({-2.89,.823+h,s*.422},{.616,1.134,s*.423},.073,.066,oak);
  m.rod({.585,1.113,.423*s},{.775,1.173,.328*s},.035,leather,4);
  m.rod({-1.626,.787,.324*s},{-1.626,.938+h,.423*s},.032,iron);
 }
 for(int i=0;i<(river?1:2);i++){
  double r=river?.713:(i?.632:.529),xx=river?-2.93:(i?-3.998:-2.156);
  double g=river?(d[23]-d[20])*.5:-.1185;
  double left=river?h+r-g:support::hub(33+xx,-62.79,r)-m.root.o.y;
  double right=river?h+r+g:support::hub(33+xx,-61.21,r)-m.root.o.y;
  for(int s:{-1,1})wheel(m,{xx,s>0?right:left,.79*s},r,path.d,oak);
  m.rod({xx,left,-.79},{xx,right,.79},.061,iron);
 }
 auto cart=m.local({Y*h});
 double len=river?2.047:2.84,center=-1.741-len*.5;
 for(int i=0;i<8;i++)m.box({center,.838,(i-3.5)*.159},{len,.087,.156},tint(oak,.91+.03*i));
 for(int s:{-1,1}){
  m.box({center,.744,s*.466},{len,.156,.115},oak);
  for(int j=0;j<(river?4:2);j++)m.box({center,.934+j*.106,s*.619},{len,.1,.057},tint(oak,.974+.064*sin(j)));
  for(double xx:{center-len*.472,center,center+len*.472}){
   m.box({xx,1.021,.672*s},{.076,river?.573:.441,.059},oak);
   for(double y:{.864,1.051})m.rod({xx,y,.695*s},{xx,y,.71*s},.014,iron);
  }
 }
 if(river){
  m.box({-3.75,1.061,0},{.05,.447,1.204},oak);
  m.box({-2.146,1.334,0},{.405,.076,1.26},wood);
  m.box({-1.591,.94,0},{.34,.052,.762},oak);

  barrel(m,{-3.156,.882,0},71);
 }else{
  for(int j=0;j<3;j++)barrel(m,{-2.216-j*.789,.882,0},79+j);
 }
}
