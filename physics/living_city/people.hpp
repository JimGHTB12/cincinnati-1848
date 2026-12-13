#pragma once
#include "mesh.hpp"
#include "motion.hpp"
#include "contact.hpp"
#include "gestures.hpp"
#include "counterpose.hpp"
#include "carter.hpp"
#include "thresholds.hpp"
#include "../uncanny_life/stance28.hpp"
#ifdef CAPTURE_LIVING_POSE
#include "observe.hpp"
#endif

enum Dress { FROCK, LINEN, WAISTCOAT, SHAWL, COACHMAN };
struct Person{
 int id;
 Dress dress;
 C cloth,skin;
 double scale=1;
 bool seated=false, reins=false;
};
constexpr C umber=0x805139,ochre=0xb17850,rose=0xc68d71,olive=0xad7553,ebony=0x694331;
constexpr C cream=0xd4c8ad,indigo=0x383c46,russet=0x6b4036,moss=0x505446;
constexpr C pants[]={0x4b453e,0x534638,0x403d3b,0x3a3733,0x524f49,0x51483f,0x696052};
constexpr C hair[]={0x39281e,0x534030,0x271f1a,0x73533d,0x39261c,0x342d26,0x57483d};
constexpr C vests[]={0x695342,0x5a4938,0x49463d,0x4e342b,0x82745a,0x693e2f,0x584637};

// Steady response of m x'' + 2 zeta w0 m x' + k x = k A sin(wt + phase).
// Random-access motion retains inertia even when samples are requested out of order.
double response(double wt,double w,double w0,double zeta=.23){
 double r=w/w0,u=1-r*r,v=2*zeta*r;
 return (u*sin(wt)-v*cos(wt))/(u*u+v*v);
}
V hinge(V hip,V ankle,double thigh,double shin,V pole){
 V d=ankle-hip; double l=d.length();V e=d.unit();
 double a=clamp((l*l+thigh*thigh-shin*shin)/(2*l),0.,thigh);
 return hip+e*a+(pole-e*pole.dot(e)).unit()*sqrt(max(0.,thigh*thigh-a*a));
}
#include "../xpbd_cloth_equine/actor50.hpp"
#include "portrait.hpp"
#include "../uncanny_life/portrait.hpp"
#include "hands.hpp"
#include "porter.hpp"
#include "cast31.hpp"
namespace cast28 {
// Exclude the hands that depend on the instantaneous rope or folded sheet.
// Their grip, prop, pose and cloth callbacks are independent of rendering.
inline bool selected(int id,int s){
 switch(id){
 case 28: case 4:return false;
 case 29: case 5:return id==29?s<0:s>0;
 case 3: case 10: case 11: case 16: case 19: case 20: case 21:
 case 31: case 32: case 33: case 37: case 38: case 39: case 40:
 case 41:return true;
 default:return false;
 }
}
inline V cuffMillimetres(const Mesh& m,V worldCuff){
 return ::porter::toLocal(m.root,worldCuff)*1000.;
}
}
#include "exchange.hpp"
#include "grasp.hpp"
#include "millinery.hpp"
#include "stationer.hpp"
#include "cloth25.hpp"
#include "../uncanny_life/rig28.hpp"
void head(Mesh&m,Person p,double t,double q){
 C s=p.skin, h=(s==umber||s==ebony)?0x281f19:hair[p.id%7];
 if(p.id==4)h=0x827464;
 bool woman=p.dress==SHAWL,straw=p.dress==LINEN&&p.id%3!=1;
 if(rig28::selected(p.id))rig28::head(m,p,t);
 else portrait(m,p,t,s,h,woman);
 if(p.id==4)stationer::glasses(m);
 if(woman){
  milliner::bonnet(m,p,q,t);
 }else{
  bool cap=(p.dress==LINEN&&!straw)||p.id==6;
  C felt=p.id==4?0x332823:p.id==5?0x292827:p.id==6?0x41443e:p.id==38?0x846e54:p.id==40?0x524538:p.id==41?0x3c332e:straw?0xb6945a:(cap?0x544c40:0x292623);
  double w=straw?.182:.135+.007*cos(q),ht=straw?.105:.123+.018*(p.id%4);
  if(p.id==4){w=.147;ht=.182;}
  if(p.id==5){w=.157;ht=.103;}
  auto tilt=m.local(pitch(p.id==6?-.174:p.id==5?.051:.042*sin(q)-.055,{0,.058,0}));
  if(cap){
   life28::cap(m,felt,q);
  }else{
   milliner::hat(m,felt,ht,w,straw,q);
  }
 }
}
#include "tailoring.hpp"
#include "../hero_sculpt/drape.hpp"
#include "shawl.hpp"
#include "tailoring_cut.hpp"
// Fitted sleeve with compression at the inner elbow and a rounded sleevehead.
void armCloth(Mesh&m,V shoulder,V elbow,V cuff,C c,double q,bool rolled){
 V a=(elbow-shoulder).unit(),b=(cuff-elbow).unit();
 double bend=(a-b).length(),f=rolled?.746:.568;
 auto sleeveBase=[&](double u,double v){
  double ang=tau*u,t=smooth((v-f+.105)/.21);
  V p=v<f?mix(shoulder,elbow,v/f):mix(elbow,cuff,(v-f)/(1-f));
  if(fifty::current.id==19&&abs(v-f)<.182){
   double h=(v-f+.182)/.364;
   V start=mix(shoulder,elbow,(f-.182)/f),end=mix(elbow,cuff,.182/(1.-f));
   p=mix(mix(start,elbow,h),mix(elbow,end,h),h);
   t=h;
  }
  auto frame=vertical(p,mix(a,b,t));
  double bunch=exp(-pow((v-f)*10,2));
  double folds=.0023*sin(7*ang+q+v*6)+.0022*cos(9*ang-q-4*v)
               +(.0016+.004*bunch*bend)*sin(64*v+3.8*sin(ang+q)+q);
  double radius=.074-.021*smooth(v/f)+.007*bunch-.012*t*pow(v,5)+folds;
  radius+=.0047*gaussian((v-.32)/.135)+.0068*gaussian((v-.743)/.119)
         +.0074*tuck((v-.43+.054*cos(ang+q))/.033)+.0057*tuck((v-.87-.031*cos(ang*2))/.023)
         +.0067*tuck((v-.57+.081*sin(ang+q))/.029)*(.24+bend)
         -.0046*gaussian((v-.928)/.044);
  if(rolled)radius+=.009*smooth(v);
  if(fifty::current.id==19){
   double axis=v+.063*sin(ang+q)+.019*sin(3*ang-v*2+q);
   radius=.071-.016*smooth(v/f)+.008*smooth(v)+.006*bunch+.37*folds
          +.0063*tuck((axis-.455)/.077)+.0047*tuck((axis-.681)/.059)
          +.0038*sin(5*ang+4*v+q)*gaussian((v-.437)/.34);
  }
  // Cap the shoulder without an intersecting sphere or ball joint.
  double cap=sat(v*7);
  radius*=sqrt(1.-.96*(1-cap)*(1-cap));
  double dy=-.074*(1-cap)+.006*sin(ang*3+q)*bunch;
  return frame({radius*cos(ang),dy,radius*sin(ang)});
 };
 fifty::Draped dx50(m,6+fifty::current.side,16,22,true,rolled,sleeveBase);
#ifdef BAKE50
 return;
#endif
 auto sleeve=[&](double u,double v){return sleeveBase(u,v)+dx50(u,v);};
 if(fifty::current.id==19){
  constexpr int n=52,h=68;
  m.seam(m.verts.size(),n+1,h+1);
  m.softPatch(m.verts.size(),(n+1)*(h+1),m.faces.size(),2*n*h);
  m.surface(n,h,c,22,[&](double u,double v){return sleeveBase(u,v)+dx50(u,v)*.29;},true,true);
  return;
 }
 m.surface(28,45,c,10,sleeve,true,true);
 fabric(m,28,45,.442,rolled?.367:.578,rolled?living_fibres::flax:living_fibres::worsted,q,c,true);
}
void human(Mesh&m,Person p,double t,double distance=0,double walk=0,double grade=0,bool talk=false,V* grips=nullptr,double brace=0,double rollSeat=0,bool locate=false,Basis* palms=nullptr,const Basis* goals=nullptr){
 fifty::Costume costume50(p.id,t);
 auto scale=m.local(yaw(0,{},p.scale));
 V* capture=socket08::active()&&!locate?socket08::slot(p.id):nullptr;
 if(capture){
  locate=true;
  socket08::axes(capture+8,m.root);
  capture[13]={double(p.id),double(p.dress),p.scale};
  capture[14]={double(p.skin),double(p.cloth),talk?1.:0.};
  capture[15]={distance,walk,grade};
 }
 bool woman=p.dress==SHAWL,coat=p.dress==FROCK||p.dress==COACHMAN,driver=p.dress==COACHMAN||p.reins;
 bool sitting=p.seated||driver;
 C jacket=p.cloth,shirt=woman?jacket:0xd6cdb9,trousers=pants[p.id%7];
 if(p.id==5)trousers=0x81755e;
 if(p.id==6){trousers=0x494037;shirt=0xc0b59f;}
 C vest=p.dress==WAISTCOAT?jacket:vests[p.id%7],sleeveC=coat||woman?jacket:(p.dress==LINEN?jacket:shirt);
 double q=p.id*2.39996,w=(woman?1.07:1.37)+.046*sin(q),cycle=distance/(p.scale*w)+fract(q);
 threshold::Entry porch(p.id,t);
 stride::Law gait(p.id,p.scale,woman);
 const bool mobile=!sitting&&p.id!=28&&p.id!=29&&!porch.active();
 if(mobile)cycle=gait.phase(distance);
 double a=tau*cycle;
 gestures::Action action(p.id,t);
 int garmentStart=m.faces.size();
 double breathe=.006*sin(1.49*t+q)+.003*sin(2.13*t+q);
 double sway=.014*sin(.88*t+q)+.009*sin(.38*t+2*q);
 double swing=walk*sin(a-.24);
 double idle=sitting?0.:1.-walk;
 double balance=idle*tanh(2.4*sin(t*(.215+.043*sin(q))+q));
 // A supported spectator looks out across the water. A small, settled
 // transfer of weight lets the hat register during a long exposure.
 if(p.id==24){balance=.291+.123*balance;sway*=.27;}
 double lateral=.046*balance;
 // Loaded leg is straighter. Transfer the pelvis towards the planted ankle.
 double reach=.073+.055*sin(q);
 double stance=p.id==28?.212:.119+.02*cos(q);
 double lower=.009*idle*(1-abs(balance));
 V pelvis{.012*sin(q+t*.74)+reach*.51*balance,sitting?.54:.968-lower-walk*(.036+.029*cos(2*a-.58))+.002*sin(q+t*1.36),sway-.031*swing+lateral};
 if(mobile){
  // Contralateral pelvis and ribs, with a brief yielding stance after
  // heel impact. A slower step drops the vertical excursion visibly.
  double phase=a-.314;
  double weight=(.945+.055*cos(.74*t+q))*walk;
  double follow=-sin(phase);
  double side=(woman?.033:.039)*weight*follow;
  pelvis.z+=side+.031*swing;
  pelvis.y+=(.031*cos(2*a-.58)-.023*cos(2*phase)-.0048*cos(4*phase+.81))*walk;
  pelvis.x+=.013*sin(2*a+.52)*weight;
  if(p.id==31||p.id==32){
   // Heel acceptance, followed by a rise over the loaded straight leg.
   double f=fract(cycle*2.);
   double yield=sin(pi*sat(f/.42));
   pelvis.y+=weight*(.008*sin(tau*f-1.44)-.009*yield*yield);
   pelvis.z-=weight*(p.id==31?.016:.01)*sin(a-.49);
   if(p.id==32){
    // Check the body's progress over the planted leg to match her pace.
    double listen=gestures::cue(t,46.094,47.404,.428,.49);
    pelvis.x-=.046*listen*smooth((.66-f)/.42)*smooth(f/.21);
    pelvis.z-=.021*listen;
   }
  }
 }
 // Lower the seated pelvis until the trouser seat takes weight.
 if(p.id==19)pelvis.y-=.044;
 if(p.id==24)pelvis.x=.023+.003*cos(.697*t);
 if(porch.active()){
  pelvis.y-=porch.lower;pelvis.z+=porch.shift;
  pelvis.x-=reach*.51*balance;
 }
 action.shift(balance,pelvis);
 porter::State carry(t);
 if(p.id==37)carry.stoop(pelvis);
 counterpose::Load load(p.id,t);
 V compensate=m.root.vec(load.pelvis);
 pelvis.y+=grade*balance*m.root.vec({reach,0,stance}).z/p.scale;
 struct Sole08{V foot,offset; double bend,slope;Basis turn;} soles[2];
 for(int s:{-1,1}){
  auto plant=gait.foot(cycle,s,distance,p.scale);
  double bend=mobile?walk*plant.roll:0.;
  double az=(s*.187)*(1-walk)+plant.heading*walk;
  double dx=mobile?mix({s*reach,0,0},plant.o,walk).x:s*reach;
  double dz=mobile?(s*stance*(1-walk)+plant.o.z*walk):s*stance;
  V foot{sitting?.55+.055*s:dx,.082,sitting?.155*s:dz};
  if(porch.active())porch.shoe(foot,bend,az,p.scale,s);
  if(p.id==28)load.place(foot,bend,s);
  foot.x+=action.reach(s);foot.y+=.068*action.toe(s);
  double slope=atan(grade*m.root.i.z/p.scale);
  Basis turn=yaw(az);
  if(mobile||porch.active()){
   double rocker=bend<0?.184:-.071;
   V delta=turn.vec(X*rocker-pitch(bend).vec({rocker,-.082,0}));
   foot=foot+delta-Y*.082;
   if(!porch.active())foot.y+=plant.height*walk;
  }
  if(grade){
   V anchor=foot+turn.vec(pitch(bend).vec({bend<-.016?.184:bend>.016?-.071:.045,-.082,0}));
   V world=m.root({anchor.x,0,anchor.z});
   foot.y+=(support::patch(world.x,world.z)-m.root.o.y)/p.scale;
   foot.y-=sin(slope)*(anchor.x-foot.x);
  }
  if(p.id==31||p.id==32){
   // Resolve both the stacked heel and the curved welt. A single
   // pivot misses proud stones a few centimetres to either side.
   Basis boot=m.root*pitch(slope,foot)*turn*pitch(bend);
   double raise=-1.;
   auto test=[&](V local){
    V q=boot(local);
    raise=max(raise,(support::patch(q.x,q.z)-q.y)/p.scale);
   };
   for(int j=0;j<24;j++)test(cutting::heel(tau*j/24.));
   for(int j=0;j<40;j++)test(cutting::sole(tau*j/40.,0.,woman));
   foot.y+=raise+plant.height*walk;
  }
  V hip=pelvis+load.pelvis+Z*(.091*s)+Y*(s*balance*.005);
  if(mobile)hip=hip+V{-.032*s*cos(a-.047)*walk,.011*s*sin(a-.32)*walk,0};
  soles[(s+1)/2]={foot,p.id==37?hip-pelvis:hip,bend,slope,turn};
 }
 if(p.id==37){
  // Limit straightening before two-bone IK encounters a singularity
  // on the downhill foot. A soft minimum avoids a popped knee.
  for(const auto& sole:soles){
   V r=pelvis+sole.offset-sole.foot;
   double limit=sqrt(max(.01,.881*.881-r.x*r.x-r.z*r.z));
   double surplus=r.y-limit;
   pelvis.y-=.5*(surplus+sqrt(surplus*surplus+.000069));
  }
 }
 if(!sitting&&p.id!=37){
  stance28::Leg stance[2];
  for(int j=0;j<2;j++)stance[j]={soles[j].offset,soles[j].foot};
  stance28::seat(stance);
  for(int j=0;j<2;j++)soles[j].offset=stance[j].hip;
 }
 if(!locate){
#ifdef CAPTURE_LIVING_POSE
 if(measured::observer)measured::observer->centre=m.root(pelvis+load.pelvis);
#endif
 hero::StrideLeg legs[2];
 // A distinct heel roll, planted interval, propulsive toe pivot and
 // unsupported swing. Measure the grade at the supporting sole.
 for(int s:{-1,1}){
  V foot=soles[(s+1)/2].foot,hip=soles[(s+1)/2].offset;
  if(p.id==37)hip=pelvis+hip;
  double bend=soles[(s+1)/2].bend,slope=soles[(s+1)/2].slope;
  Basis turn=soles[(s+1)/2].turn;
  V knee=hinge(hip,foot,.438,.451,{1,0,.108*s});
  {
#ifdef CAPTURE_LIVING_POSE
   V hipWorld=m.root(hip),kneeWorld=m.root(knee),footWorld=m.root(foot);
#endif
   auto plane=m.local(pitch(slope,foot)*turn*pitch(bend));
#ifdef CAPTURE_LIVING_POSE
   if(measured::observer)measured::observer->foot(m,hipWorld,kneeWorld,footWorld,s);
#endif
   if(p.id==31){
    auto& leg=legs[(s+1)/2];
    Basis footPose=pitch(slope,foot)*turn*pitch(bend);
    leg={knee,footPose({-.071,-.082,0}),footPose({.186,-.076,0})};
   }
   cutting::boot(m,q,s,woman);
  }
  cutting::trouser(m,pelvis+load.pelvis,hip,knee,foot,trousers,q+s,s);
 }
 garmentCode(m,garmentStart,wool);
 cutting::waist(m,pelvis+load.pelvis,trousers,q);
 if(woman)cutting::skirt(m,p,pelvis,t,q,a,walk,legs);
 if(coat){
  // Visible passers-by, coachman and men at Cassilly’s have a separate
  // constraint solve. Distant standing men retain the analytic drape.
  if(driver||p.id==11||p.id==4||p.id==5||p.id==6||p.id==15||p.id==17||p.id==21||p.id==25||p.id==32)
   hero::frock(m,pelvis,jacket,t,q,a,walk,sitting,balance);
  else frock(m,pelvis,jacket,t,q,a,walk,sitting,balance);
 }
 }
 double turn=(talk?.095:.038)*sin(.97*t+q)-.115*walk*cos(a-.23)+idle*.117*cos(q);
 double lean=(sitting?-.105:-.032)+breathe-.036*walk+idle*(.035*sin(1.4*q)-.027*sin(.7*t+q));
 double cant=.061*balance-.024*walk*sin(a);
 if(p.id==24){
  lean=-.018+breathe*.59;
  turn=.023*sin(t*.69+q);
  cant=.021+.009*balance;
 }
 if(mobile){
  turn+=walk*(.026*cos(a-.13)-.048*cos(a-.73)+.011*sin(2*a-1.21));
  lean-=walk*(.014*cos(2*a-1.17)+.0061*sin(a+.42));
  cant+=walk*(.064*sin(a-.42)-.0081*sin(2*a+.78));
  if(p.id==31||p.id==32){
   cant+=walk*.042*sin(a-.652);
   turn+=walk*(p.id==31?.063:.048)*cos(a-.131);
   lean-=walk*.018*sin(2.*a-.56);
   if(p.id==32)turn-=.126*gestures::cue(t,46.133,47.357,.441,.5)*(.76+.24*cos(a));
  }
 }
 carter::Motion reinMotion(p.id==19,t);
 double slack=0.,tug=0.,settle=p.id==19?gestures::cue(t,54.86,58.21,.66,1.46):0.;
 if(driver){
  double pace=(p.id==16?1.22/1.74:.91/1.51)*tau;
  double j=pace*t+q+.29*sin(.93*t);
  slack=sin(2*j-.89)+.52*sin(j+.57);
  double at=p.id==16?42.16:7.32;
  tug=smooth((t-at+.42)/.52)*smooth((at+.88-t)/.61);
  lean+=-.068-.123*settle-.042*sin(.91*t+.84*q)-.047*tug+.012*slack+brace;
  cant+=rollSeat+.023*sin(j)+.045*tug;
  turn+=.057*sin(j*.38)+.134*tug;
 }
 if(porch.active()){turn+=porch.turn;lean+=porch.lean;cant-=.091*porch.arm;}
 if(p.id==40)turn-=.247*gestures::cue(t,47.876,50.134,.728,.812);
 action.upper(turn,lean,cant);
 if(p.id==37)carry.spine(turn,lean,cant);
 if(p.id==19){
  reinMotion.answer(lean,cant,turn);
  // Seat stays fixed. Flexion through the back follows the yielding hand.
  pelvis.y-=.029*reinMotion.follow;
 }
 Basis waistband=m.root*Basis{pelvis};
 auto chest=m.local(yaw(turn,pelvis)*pitch(lean)*Basis{{},X,{0,cos(cant),sin(cant)},{0,-sin(cant),cos(cant)}});
 if(capture){
  socket08::axes(capture+4,m.root);capture[12]=m.root.o+compensate;
 }
 if(!locate){
 C body=coat?jacket:(p.dress==WAISTCOAT?vest:sleeveC);
 if(p.id==28||p.id==29||p.id==37){
  int begin=m.verts.size();
  life28::workshirt(m,p,t,q);
  if(p.id==37){
   // Anchor the tucked shirt and lower brace ends to the trouser waist.
   // Let the cloth above the belt unfold into the leaning torso.
   for(size_t i=begin;i<m.verts.size();i++){
    V v=porter::toLocal(m.root,m.verts[i]);
    if(v.y<.274){
     V tucked=waistband({.69*v.x,v.y,.717*v.z});
     m.verts[i]=mix(tucked,m.verts[i],smooth((v.y-.088)/.186));
    }
   }
  }
  if(p.id==28)load.spine(m,begin,compensate);
 }
 else{
 bodice(m,p,q,body,woman);
 if(!rig28::selected(p.id))m.rod({0,.522,0},{.013,.674,0},.064,p.skin,14,15);
 m.loft({{.52,.101,.119},{.592,.079,.079},{.618,.072,.074}},shirt,10,22);
 if(!woman&&p.dress!=LINEN){
  m.loft({{.518,.111,.126},{.566,.091,.096},{.58,.084,.084}},tint(body,.9),10,22);
  m.loft({{.579,.082,.084},{.599,.078,.079}},0x322924,10,22);
 }
 if(woman){
  cutting::shawl(m,p,t,q,a);
 }else{
  if(coat||p.dress==WAISTCOAT){
   m.loft({{.092,.041,.093,.108},{.206,.046,.089,.092},{.388,.045,.113,.113},{.51,.041,.104,.093}},vest,10,16);
   m.patch({.147,.536,-.082},{.166,.344,-.004},{.166,.344,.004},{.147,.536,.082},shirt,10);
   for(int s:{-1,1}){
    C lapel=tint(body,1.21);
    m.patch({.154,.551,.069*s},{.16,.479,.122*s},{.16,.417,.105*s},{.154,.236,0},lapel,10);
    m.oval({.14,.534,.038*s},{.028,.027,.049},0x302823);
    m.patch({.076,.582,0},{.057,.576,.066*s},{.138,.486,.064*s},{.136,.526,0},shirt,10);
    m.rod({-.133,.387,.023*s},{-.125,.233,.012*s},.0019,tint(body,.72),10,5);
   }
   if(coat){
    for(int s:{-1,1})m.oval({-.139,.116,.068*s},{.008,.009,.009},0x382c25,4,7,4);
   }
   if(p.id%3==2)m.sweep(18,.0027,brass,12,[](double u){return V{.154-.043*u*u,.204-.056*sin(pi*u),u*.142};},5,Y);
   for(int i=0;i<5;i++)m.oval({.15+.01*sin(i*.75),.142+.043*i,0},{.007,.009,.009},brass,12,8,4);
  }else{
   m.loft({{.026,.15,.188},{.068,.149,.184}},leather,4,24);
   if(p.id!=19)for(int s:{-1,1})m.cord({{.123,.061,.098*s},{.102,.3,.119*s},{.093,.484,.143*s},{0,.548,.143*s},{-.104,.435,.138*s},{-.128,.08,.076*s}},.014,0x66503a,10);
  }
 }
 }
 }
 for(int s:{-1,1}){
  double beat=sin(t*(1.04+.16*cos(q))+q+.41*sin(.36*t+q))+.23*sin(t*2.42+q);
  double pause=smooth((sin(.428*t+q)+.56)*2.1);
  double gesture=talk&&s==(p.id%2?1:-1)?pause*smooth((beat+.03)*.98):0.;
  V shoulder{.012,.477+.012*s*sin(q),(.181+.009*cos(q))*s};
  double reachArm=(.161+.021*cos(q))*s*walk*cos(a-.54);
  if(mobile)shoulder.y+=.009*sin(a+.83)*s*walk;
  V wrist{.052+reachArm+.014*sin(q+t)+.309*gesture,
          -.091+.05*walk*abs(cos(a-.27))+.389*gesture,s*(.221+.01*sin(t+q)+.032*gesture)};
  if(mobile){
   wrist.x+=walk*(.024+.012*sin(2*a-.517)+.021*sin(q*.55+s));
   wrist.y+=walk*(.0078*sin(2*a+1.3)+.014*s*cos(a-.74));
   wrist.z+=s*walk*(.0069*sin(a+.143)+.0115*sin(q+s*.9));
  }
  if(p.id==32){
   // Clear the flaring side of the frock on the returning swing.
   // The arm rolls out from the shoulder, then falls back at the front.
   double back=smooth((.178-wrist.x)/.236);
   wrist.z=s*(.272+.045*back+.005*sin(a+.43*s));
   shoulder.z+=s*.012*back;
  }
  if(!sitting && talk && p.id%3==0 && s==1)wrist={.092,.119,.188};
  if(p.id==23&&s==-1)wrist={-.048,.122,-.189};
  if(p.id==22&&s==1)wrist={.198,.091,.066};
  if(p.id==3&&s==-1)wrist={.097,.142,-.158};
  if(sitting)wrist={.361,.118,.151*s};
  if(driver){
   double pull=(s>0?.124:.052)*tug;
   wrist={.383+.069*settle+.027*s+.019*slack-pull+.014*sin(1.53*t+q+s),
          .196-.057*settle+.027*s+.019*cos(2.84*t+q+s)+pull*.72-.036*slack-.32*brace,
          .122*s+.039*sin(.93*t+q)+.021*tug};
   shoulder.x+=.017*s-.021*tug;
   if(p.id==19)reinMotion.guide(wrist,shoulder,s);
  }
  if(woman){
   if(s>0)wrist={.148+.035*sin(a),.002+.026*cos(a),.236+.014*cos(t+q)};
   else wrist={.094+reachArm*.69,-.045+.053*abs(cos(a+.42)),-.264-.031*sin(a-.48)};
  }
  if(porch.active()){
   wrist.x+=.097*s*porch.arm;
   wrist.z+=s*.063*porch.walk;
   if(p.id==38&&s==-1){
    double point=gestures::cue(t,49.317,52.387,.79,.611);
    wrist=mix(wrist,{.253,.319,-.256},point);
   }
   if(p.id==38&&s>0)wrist=mix(wrist,{.115,.143,.174},.84*gestures::cue(t,46.684,49.731,.79,.52));
   if(p.id==39&&s>0){
    double hold=gestures::cue(t,47.239,52.084,.92,.747);
    wrist=mix(V{.166,.129,.117},V{.158,.309,.053},.93*hold);
   }
  }
  if(p.id==40&&s>0)wrist={.043+.047*cos(a-.69),-.039+.019*sin(2*a+1.17),.313+.018*sin(a-.613)};
  action.reachArm(wrist,shoulder,s);
  if(p.id==37)carry.shoulder(shoulder,s);
  double contact08=0.,pinch08=0.;
  Basis paper08;
  if(p.id==4||(p.id==5&&s<0)){
   exchange08::Sheet page(t);
   contact08=page.attach(p.id,s);pinch08=page.pressure(p.id,s);
   paper08=page.hand(m.root,p.id,s,p.scale);
   if(p.id==4){
    // Let go of the lower fold first, and withdraw under it. The counter
    // hand stays open while the listener draws the upper corner away.
    double peel=sin(pi*contact08);
    wrist=mix(wrist,V{.143,.069+.049*s,.237*s},smooth((t-35.4)/.624));
    wrist.y-=.062*peel;
    wrist.x-=.072*peel;
   }
  }
  if(p.id==3&&s>0){
   // Keep the brush on the near shoulder, clear of the girth.
   double stroke=3.74*t+.31*sin(t*1.6);
   V contact{33.084+.095*cos(stroke),ground(-62)+1.31+.092*sin(stroke),-61.61+.013*sin(t*1.43)};
   V delta=contact-m.root.o;
   V target={delta.dot(m.root.i),delta.dot(m.root.j),delta.dot(m.root.k)};
   target=target*(1./(p.scale*p.scale));
   wrist=mix(wrist,target-(target-shoulder).unit()*.071,.37+.63*action.brush);
  }
  V arm=wrist-shoulder;
  if(arm.length()>.571)wrist=shoulder+arm.unit()*.571;
  if(contact08>0.){
   wrist=mix(wrist,paper08.o,contact08);
   V direction=wrist-shoulder;
   double distance=direction.length()-.549;
   shoulder=shoulder+direction.unit()*(.5*(distance+sqrt(distance*distance+.000057)));
  }
  Basis gripFrame;
  if(goals){
   gripFrame=grip37::reach(goals[(s+1)/2],m.root(wrist),s,carry.grip);
   wrist=porter::toLocal(m.root,gripFrame(grip37::wrist(s)));
  }
  V pole{-1,-.7,s*(.33+.43*smooth((wrist.y+.026)/.186))};
  // Project the pole down and away from the flank. A rearward pole
  // becomes antiparallel to the inward-reaching brush over the withers.
  if(p.id==3 && s>0)pole={-.218,-.796,.839};
  if(p.id==37){
   carry.arm(pole,s);
   V dir=wrist-shoulder;
   double stretch=dir.length()-.564;
   shoulder=shoulder+dir.unit()*(.5*(stretch+sqrt(stretch*stretch+.000061)));
  }
  V elbow=hinge(shoulder,wrist,.302,.274,pole);
  // The leading shoulder yields first. Keep the original gripping hand
  // frame at the cleat while the loaded elbow folds and the off hand checks.
  V palmAxis54=wrist-elbow;
  if(p.id==28 && t>20.731 && t<21.32){
   double u=t-20.731;
   double load54=smooth(u/.094)*exp(-4.8*u)*cos(10.6*(u-.083))*smooth((.589-u)/.167);
   double check54=smooth((u-.031)/.104)*smooth((.502-u)/.321);
   shoulder=shoulder+(s<0?V{.057,-.062,-.027}:V{-.021,-.023,.031})*load54;
   if(s>0)wrist=wrist+V{-.076,.083,.059}*check54;
   pole=pole+V{.24,-.08,-.48}*load54;
   elbow=hinge(shoulder,wrist,.302,.274,pole);
   if(s>0)palmAxis54=wrist-elbow;
  }
#ifdef MEASURE_ARMS
  measure_arm(p.id,s,t,shoulder,wrist,elbow,pole);
#endif
  bool roll=p.dress==LINEN;
  V cuff=mix(elbow,wrist,roll?.31:.93);
  V cuffWorld28=m.root(cuff);
  if(!locate){
  int sleeveStart=m.faces.size();
  auto sleeve25=m.verts.size();
  fifty::current.side=s>0;
  armCloth(m,shoulder,elbow,cuff,sleeveC,q+s,roll);
  if(p.id==3 && s>0 && !roll)md25::cut::fitSleeve(m.verts,sleeve25);
  {
   auto turnback=m.local(vertical(cuff,elbow-cuff));
   C linenTint=roll?tint(sleeveC,.91):tint(sleeveC,.951);
   m.loft({{-.007,.048,.047},{-.002,.055,.056},{.016,.057,.059},{.022,.054,.055},
        {.031,.056,.058},{.036,.048,.049}},linenTint,10,22,.002,q);
  }
  if(roll){
   if(!cast28::selected(p.id,s))handwork::forearm(m,cuff,wrist,p.skin,s,q);
  }
  else m.rod(cuff,wrist,.044,shirt,10,16,.032);
  garmentCode(m,sleeveStart,coat||woman?wool:linen);
  }
#ifdef CAPTURE_LIVING_POSE
  if(measured::observer)measured::observer->side[(s+1)/2].shoulder=m.root(shoulder);
#endif
  if(goals){
   if(grips)grips[(s+1)/2]=gripFrame.o;
   if(capture)socket08::arm(capture,s,gripFrame,m.root(shoulder),m.root(elbow),m.root(cuff),m.root(wrist),
                      gripFrame.o,carry.grip,0.,carry.lift);
   if(!locate){
    Basis old=m.root;
    m.root=gripFrame;
    int handFirst=m.verts.size();
    hm31::porter(m,s,p.skin,t,carry.grip,carry.lift,cast28::cuffMillimetres(m,cuffWorld28));
#ifdef CAPTURE_LIVING_POSE
    if(measured::observer){
     measured::observer->hand(m,handFirst,s);
     auto& sample=measured::observer->side[(s+1)/2];
     sample.grip=gripFrame.o;sample.wrist=gripFrame(grip37::wrist(s));
    }
#endif
    m.root=old;
   }
   continue;
  }
  double flick=p.id==28&&s>0?gestures::cue(t,19.665,20.227,.174,.329):0.;
  Basis neutral08=vertical(wrist,palmAxis54)*pitch(.141*sin(q+s)+.15*gesture-.269*flick)*yaw(-.411*flick);
  auto hand=m.local(exchange08::orient(neutral08,paper08,wrist,contact08));
  if(palms)palms[(s+1)/2]=m.root;
  if(grips)grips[(s+1)/2]=m.root({.003,.098,-.028*s});
  if(locate&&!capture)continue;
  if(!capture&&p.id==3&&s>0){
   m.oval({.005,.078,-.039},{.064,.084,.023},0x744a2a,3,13,6);
   m.oval({.005,.078,-.061},{.062,.081,.026},0x967a51,15,12,6);
   for(int i=-3;i<=3;i++)m.rod({.013*i,.041,-.079},{.013*i,.118,-.079},.004,hemp,15,5);
  }
  double close=driver||p.id==28||p.id==29||p.id==4||p.id==3?1.:.12;

  if(p.id==31&&s<0)close=.92;
  if(p.id==32)close=.279+.061*cos(a+.39*s);
  if(p.id==40&&s>0)close=.973;
  if(p.id==5&&s>0)close=.881;
  if(p.id==39&&s>0)close=.57;
  if(p.id==28&&s>0)close=1.-.912*gestures::cue(t,19.598,21.788,.078,.388);
  if(p.id==29)close=1.-.91*smooth((t-27.285)/.113);
  if(p.id==4)close=.147+.447*pinch08;
  if(p.id==5&&s<0)close+=.461*pinch08;
  if(capture){
   // Recover the parent chest transform after entering the hand scope.
   Basis r{capture[4],capture[5],capture[6],capture[7]};
   socket08::arm(capture,s,m.root,r(shoulder),r(elbow),r(cuff),r(wrist),
                 m.root({.003,.098,-.028*s}),close,p.id==5&&s<0?action.answer:0.);
   continue;
  }
#ifdef CAPTURE_LIVING_POSE
  int handFirst=m.verts.size();
#endif
  if(cast28::selected(p.id,s))
   hm31::draw(m,p.id,s,p.skin,t,q,close,p.id==5&&s<0?action.answer:0.,cast28::cuffMillimetres(m,cuffWorld28));
  else handwork::draw(m,p.id,s,p.skin,t,q,close,p.id==5&&s<0?action.answer:0.);
#ifdef CAPTURE_LIVING_POSE
  if(measured::observer)measured::observer->hand(m,handFirst,s);
#endif
 }
 if(locate&&!capture)return;
 double glance=.118*sin(.644*t+q)+.206*tanh(3*sin(.319*t+q))+.045*sin(2.71*t+q);
 if(driver)glance+=.27*tug-.16*sin(.874*t);
 double nod=-.05-.188*settle+.035*sin(1.13*t+q)+.04*walk*sin(2*a)-.105*tug-.48*brace;
 action.gaze(glance,nod);
 if(p.id==38){
  glance+=.741*gestures::cue(t,48.805,54.16,1.033,.815);
  nod-=.32*gestures::cue(t,46.43,48.505,.5,.414);
 }
 if(p.id==39){glance+=.642*gestures::cue(t,48.773,51.961,.636,.419);nod-=.067;}
 if(p.id==40){glance-=.811*gestures::cue(t,47.551,50.487,.632,.574);nod+=.121;}
 if(p.id==37){
  glance=glance*.48-.266*gestures::cue(t,32.3,34.75)+.366*gestures::cue(t,36.856,39.153);
  nod+=.134*carry.lift+.218*carry.weight-.217*gestures::cue(t,38.716,40.82);
 }
 if(p.id==19){glance+=.328*reinMotion.check-.19*reinMotion.recover;nod-=.106*reinMotion.take-.108*reinMotion.spill;}
 if(p.id==4||p.id==5){
  // Each man follows his part of the moving sheet. Leave the last few
  // degrees to the eyes and let the receiver linger after release.
  bool giver=p.id==4;
  double hold=giver?gestures::cue(t,33.76,36.733,.59,.54):gestures::cue(t,34.22,37.39,.48,.69);
  exchange08::Sheet sheet(t);
  V goal=sheet.point(giver?.45:.67,giver?.42:.63);
  V d=porter::toLocal(m.root,goal)-V{.023,.699,0};
  double angle=atan2(d.y,hypot(d.x,d.z));
  glance+=hold*(clamp(atan2(d.z,d.x),-.88,.88)+.51*turn-glance);
  nod+=hold*(clamp(angle+(giver?.174:.055),-.681,-.115)-nod);
 }
 if(p.id==32){
  double listen=gestures::cue(t,46.094,47.404,.428,.49);
  nod-=listen*(.057*cos(2*a-.38)+.036*sin(a-.44));
  glance+=.087*listen*sin(a-.57);
 }
 life28::attend(m,p,t,turn,glance,nod);
 if(p.id==28)counterpose::pursue(m,t,turn,glance,nod);
 V crown{.023,.699,0};
 if(p.id==19){
  crown=crown+V{.024,-.022,.011}*reinMotion.nod;
  nod-=.126*reinMotion.nod-.055*reinMotion.catchLine;
 }
 if(p.id==28){
  crown=crown+V{.058,-.043,-.045}*load.recoil;
  nod-=.093*load.recoil;
 }
 auto face=m.local(yaw(glance-.51*turn,crown)*pitch(nod));
 if(capture){socket08::axes(capture,m.root);return;}
 head(m,p,t,q);
}
