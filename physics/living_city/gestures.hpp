#pragma once
// Actions are spelled out in seconds. A location stays planted until its
// foot has unloaded. Curves are C1 through preparation, hold and release.
namespace gestures {
inline double cue(double t,double a,double b,double up=.54,double down=.66){
 return smooth((t-a)/up)*smooth((b-t)/down);
}
struct Action{
 int id;
 double t,page,answer,approach,look,brush,reel,heave,lift,tip,hear;
 Action(int i,double time):id(i),t(time){
  page=cue(t,31.66,37.72,.93,.91);
  answer=cue(t,34.13,36.98,.72,.98);
  approach=cue(t,32.751,38.63,1.11,.97);
  look=cue(t,18.48,21.82,.62,.88);
  brush=cue(t,31.76,37.98,.83,.75);
  reel=t*3.84+.22*sin(.89*t);
  // Set the pull, yield to the weight, then pay out a short bight. The
  // next pull waits while the worker notices the approaching yawl.
  double take=cue(t,17.26,19.74,.63,.86)+cue(t,21.32,22.98,.67,.83);
  double lead=cue(t,16.86,17.79,.33,.42)+cue(t,20.58,22.04,.62,.71);
  double work=cue(t,16.43,23.74,.67,.58);
  heave=(1-work)*sin(reel-.17)+work*(.92*take-.72*lead-.38*look);
  lift=(1-work)*cos(reel)+work*(.77*lead-.6*take+.73*look);
  tip=cue(t,36.46,38.93,.84,1.02);
  hear=cue(t,id==20?41.45:42.03,id==20?44.71:45.14,.73,1.07);
 }
 double step(int s)const{
  if(id!=6&&id!=3)return 0;
  double dt=id==6?0:.971;
  double lead=s<0?0:.489;
  return cue(t,32.68-dt+lead,38.46-dt-lead,.49,.48);
 }
 double toe(int s)const{
  return sin(pi*step(s));
 }
 double reach(int s)const{
  return step(s)*(id==6?(s>0?.223:.432):(s>0?.119:.083));
 }
 void shift(double &balance,V& pelvis)const{
  if(id==6||id==3){
   double total=.5*(reach(1)+reach(-1));
   double support=toe(-1)-toe(1);
   pelvis.x+=total;
   pelvis.z+=.039*support;
   pelvis.y-=.024*(toe(-1)+toe(1));
   balance+=.36*support;
  }
  if(id==4){pelvis.x+=.053*page-.047*tip;pelvis.z-=.029*page;}
  if(id==5){pelvis.x+=.058*answer;pelvis.z+=.044*answer;}
  if(id==28){
   double cast=cue(t,19.34,20.41,.43,.49);
   pelvis.x+=.051*cast;
   pelvis.z+=.097*cast-.043*cue(t,20.24,21.79,.42,.59);
   pelvis.x+=.016-.072*heave;
   pelvis.y-=.047*(1.-heave)+.021*look;
   pelvis.z+=.057*lift-.082*look;
  }
  if(id==29){
   pelvis.z-=.031;
   pelvis.y-=.047*cue(t,23.44,26.15,.78,.83);
  }
 }
 void upper(double &turn,double &lean,double &cant)const{
  if(id==24){turn+=.113*cue(t,3.2,13.7,2.34,3.56);lean+=.052;cant+=.021;}
  if(id==25){turn+=.391*cue(t,3.27,9.86,1.72,1.935);lean-=.027*cue(t,3.48,8.715);}
  if(id==3){turn+=.16*brush+.082*sin(3.71*t);lean-=.148*brush+.084;cant-=.081*brush;}
  if(id==4){turn+=.256*page-.31*tip;lean-=.145*page;cant-=.072*page;}
  if(id==5){turn+=.217*answer;lean-=.119*answer+.081*page;cant+=.073*answer;}
  if(id==6){turn-=.427*approach;lean-=.234*approach;cant+=.101*approach;}
  if(id==7){lean-=.178*page;turn-=.246*answer;}
  if(id==8){turn+=.309*page;lean+=.111*answer;}
  if(id==9){turn-=.45*answer;lean-=.092*answer;}
  if(id==28){
   turn-=.239*lift+.325*look;
   lean-=.206-.316*heave+.017*look;
   double cast=cue(t,19.34,20.41,.43,.49);
   double catchLine=cue(t,20.338,21.636,.297,.662);
   turn+=.417*cue(t,18.96,19.758,.302,.434)-.265*cast+.221*catchLine;
   lean-=.116*cast-.216*catchLine;
   cant+=.142*lift-.087+.102*cast-.057*catchLine;
  }
  if(id==29){
   turn+=.19+.261*cue(t,23.25,26.1)+.677*cue(t,26.79,28.35,.59,.69)
          +.89*cue(t,28.42,31.88,.674,.82);
   lean-=.236*cue(t,23.44,26.15,.78,.83);
   cant+=.067;
  }
  if(id==31)turn-=.145*cue(t,47.37,49.82,.43,.81);
  if(id==32)turn-=.233*cue(t,47.088,50.739,.61,.921);
  if(id==33)turn+=.198*cue(t,47.51,49.52,.384,.773);
  if(id==20||id==21)turn-=.19*hear;
  if(id==10||id==11)turn+=(id==10?.168:-.113)*answer;
 }
 void gaze(double& yaw,double& nod)const{
  if(id==24){yaw=.081+.108*cue(t,4.,12.,1.32,1.89)+.026*sin(1.3*t);nod=-.069+.016*cos(t*.837);}
  if(id==25){yaw+=.688*cue(t,2.67,9.18,.961,.966);nod-=.077*cue(t,3.,8.59);}
  if(id==3){yaw+=.235*brush;nod+=.088-.21*brush+.066*sin(3.71*t-.5);}
  if(id==4){yaw-=.306*page-.362*tip;nod-=.368*page-.145*tip;}
  if(id==5){yaw+=.163*page+.39*answer;nod+=-.308*page+.233*answer+.114*sin(6*t)*answer;}
  if(id==6){yaw-=.136*approach+.172*tip;nod-=.253*approach+.077*answer*sin(t*6.9);}
  if(id==4){yaw+=.19*cue(t,35.31,37.03,.446,.616);nod+=.337*cue(t,35.741,37.848,.603,.479);}
  if(id==5){yaw-=.258*cue(t,35.218,37.51,.623,.619);nod-=.29*cue(t,35.529,38.047,.458,.924);}
  if(id==6){yaw+=.341*cue(t,34.926,36.829,.438,.631);nod+=.085*cue(t,35.261,36.496,.191,.573);}
  if(id==10){yaw+=.266*cue(t,34.791,36.613,.577,.651);nod-=.074*answer;}
  if(id==11){yaw-=.491*cue(t,35.493,37.916,.548,1.001);nod+=.061*answer;}
  if(id==28){
   yaw=mix(V{yaw-.21,0,0},V{-.492+.058*(t-19.16),0,0},look).x;
   nod=nod*(1-look)+(.031+.232*(-heave))*look-.201*(1.-look);
   nod-=.316*cue(t,19.78,21.31,.543,.59);
  }
  if(id==29){
   yaw+=.78*cue(t,24.01,26.92,.43,.68)+1.04*cue(t,28.12,31.43,.673,.581);
   nod-=.215*cue(t,23.44,25.19)+.39*cue(t,26.85,28.95,.39,.72);
  }
  if(id==31||id==32){
   double bell=id==31?cue(t,47.427,49.88,.461,.684):cue(t,47.121,50.964,.523,.831);
   double partner=id==31?cue(t,49.54,51.614,.46,.627):cue(t,50.41,52.337,.388,.76);
   // A passing glance between companions before they locate the bell.
   // The nearer figure notices the other person's movement a little later.
   double reply=id==31?cue(t,45.762,47.198,.536,.509):cue(t,46.143,47.331,.418,.429);
   yaw=yaw*(1-.933*bell)-.218*bell+(id==31?.598:-.712)*partner+(id==31?.787:-.716)*reply;
   nod+=(id==31?.076:-.096)*reply;
   nod=nod*(1-bell)+.241*bell+(id==31?.071:-.136)*partner;
  }
  if(id==33){yaw+=.773*cue(t,47.264,49.433,.37,.861);nod+=.199*cue(t,47.554,49.281);}
  if(id==20||id==21){yaw-=.67*hear;nod-=.064*hear;}
  if(id==10||id==11){yaw+=(id==10?.365:-.481)*answer;nod+=.035*sin(6*t)*answer;}
 }
 void reachArm(V&w,V&p,int s)const{
  if(id==24){
   if(s>0)w={-.012+.013*sin(.47*t),-.077,.233};
   else w={.114,.071+.009*sin(t*1.04),-.167};
  }
  if(id==25&&s<0)w=mix(w,V{.121,.127,-.109},cue(t,3.2,9.47,.884,.818));
  if(id==3){
   if(s<0)w={.026+.074*brush,.083+.053*brush,-.202};
   else{
    double stroke=3.74*t+.31*sin(1.6*t);
    w={.348+.064*cos(stroke)*brush,.224+.081*brush+.144*sin(stroke)*brush,.211+.057*brush};
    p.x+=.032*brush;
   }
  }
  if(id==4){
   // Pull apart the two folds of the light sheet, tilting it to a listener.
   w={.299+.096*page-.044*tip+.069*s*page,
       .085+.207*page+.061*s-.017*sin(t*2.1),s*(.094+.131*page)};
  }
  if(id==5){
   if(s<0){
    double think=cue(t,32.32,34.49,.781,.669);
    w=mix(V{.104,.171,-.13},V{.209,.508,-.066},think);
    w=mix(w,V{.465,.327+.028*sin(3.27*t),-.149},answer);
   }else w={.017+.021*sin(1.69*t),-.079+.049*answer,.273+.036*answer};
  }
  if(id==6){
   if(s>0)w=mix(V{-.041,.119,.183},V{-.037,.084,.211},approach);
   else w=mix(w,V{.201,.366+.026*sin(t*2.89),-.049},approach);
  }
  if(id==28){
   if(s<0){
    w={.341-.196*heave,.191+.256*heave,-.275-.111*lift+.081*heave};
    p.x+=.025*(1.-heave);
    double pull=cue(t,20.35,21.521,.422,.476);
    w=mix(w,V{.191,.312,-.121},pull);
   }else{
    w={.296+.084*heave,.211-.12*lift,.246-.127*heave};
    double prep=cue(t,18.77,19.735,.427,.383);
    double cast=cue(t,19.379,20.483,.409,.442);
    w=mix(w,V{.013,.042,.361},prep);
    w=mix(w,V{.553,.384,.203},cast);
    w=mix(w,V{.374,.146,-.075},cue(t,20.073,21.916,.723,.637));
    // The last two fingers free their turn at 19.663315. Let
    // momentum carry the wrist past the body, then yield at the elbow.
    double carry=cue(t,19.665,20.415,.201,.457);
    double drop=cue(t,19.714,20.541,.386,.402);
    w=w+V{.037*carry-.061*drop,-.073*carry-.103*drop,-.188*carry-.033*drop};
    p.x+=.042*cast+.024*carry;
   }
  }
  if(id==29){
   double hoist=cue(t,24.59,32.13,.78,.62);
   if(s>0){
    V carried={.297-.065*hoist+.024*sin(t*3.83),.073+.183*hoist,.252+.041*sin(t*2.42)};
    V cast={.212,.074,.364};
    V reached=mix(carried,cast,smooth((t-26.75)/.62));
    w=mix(reached,w,smooth((t-27.373)/.584));
    w=mix(w,V{.218,.556,.207},cue(t,29.38,31.12,.5,.752));
   }
   else w=mix(w,V{.343,.113+.075*hoist,.012},cue(t,22.9,26.07));
  }
  if(id==7&&s>0)w={.35,.113+.196*page,.104};
  if(id==8&&s<0)w={.199,.178+.251*answer,-.169};
  if(id==31&&s<0)w=mix(w,V{.182,.033,-.313},.711);
  if(id==31&&s>0)w=mix(w,V{.208,.396,.057},.86*cue(t,47.669,51.712,.751,.617));
  if(id==32&&s<0){
   double gesture=cue(t,48.057,49.797,.454,.557);
   w=mix(w,V{.341,.275+.056*sin(4.61*t),-.212},gesture);
  }
  if(id==20&&s>0)w=mix(w,V{.212,.214,.087},hear);
  if(id==21&&s<0)w=mix(w,V{.123,.156,-.132},hear);
 }
};
void line(Mesh&m,V right,V left,double t){
 // Working end bends over the iron at the forward guard. The load side
 // of the right-hand grip follows the released bight in messenger.hpp.
 V fitting{39.88,5.14,18.995};
 Action a(28,t);
 m.sweep(36,.0132,0x8b7251,15,[&](double u){
  return mix(fitting,right,u)+V{.061,-.132+.106*a.heave,.041+.014*a.lift}*sin(pi*u);
 },8,X);
 m.sweep(52,.014,0x876c47,15,[&](double u){
  double b=tau*1.7*u;
  return fitting+V{.052*cos(b),.011*u,.046*sin(b)};
 },6,Y);
}
}
