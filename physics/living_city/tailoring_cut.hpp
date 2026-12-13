#pragma once
#include "stride.hpp"
namespace cutting {
// Two complete trouser pieces. The upper arcs are eased into a shared
// waistband and curved seat seam. Each thigh progressively takes over
// the cloth below the fork, then the shin below the knee.
inline void trouser(Mesh&m,V pelvis,V hip,V knee,V ankle,C c,double q,int side){
 V thigh=(knee-hip).unit(),shin=(ankle-knee).unit();
 const bool porter=fifty::current.id==37;
 const double kneeBend=(thigh-shin).length();
 auto patternBase=[&](double u,double v0){
  double v=1.149*v0-.149;
  double angle=tau*u,si=sin(angle),co=cos(angle),out=si*side,back=.5+.5*co;
  double b=max(0.,v);
  V p=b<.5?mix(hip,knee,b*2):mix(knee,ankle,2*b-1);
  double alpha=smooth((b-.406)/.188);
  // Ease the back of the loaded knee round a continuous tangent.
  // A sharp centreline under a thick tube folds the inner rings through
  // one another before any compressive wrinkles are even added.
  if(porter&&b>.335&&b<.665){
   double s=(b-.335)/.33;
   V top=mix(hip,knee,.67),bottom=mix(knee,ankle,.33);
   p=mix(mix(top,knee,s),mix(knee,bottom,s),s);
   alpha=s;
  }
  Basis axis=vertical(p,mix(thigh,shin,alpha));
  double pull=gaussian((b-.511)/.087);
  double folds=.0022*cos(7*angle+2.7*b+q)+.0022*sin(47*b+1.13*sin(2*angle+q)+q)*pow(b,1.5);
  folds+=.0047*tuck((b-.911+.025*sin(2*angle+q))/.019);
  folds-=.0054*tuck((b-.948-.018*co)/.024)*back;
  folds+=.0048*tuck((b-.881+.035*sin(angle+q))/.027);
  if(porter){
   double bunch=(.0029+.0024*kneeBend)*(.37+.63*back);
   folds+=bunch*(tuck((b-.445+.022*sin(angle+q))/.042)
                 +.79*tuck((b-.556-.025*si)/.038));
  }else{
   folds+=(.0041+.0081*kneeBend)*tuck((b-.491+.035*sin(angle+q))/.021)*back;
   folds-=(.0023+.0045*kneeBend)*tuck((b-.536-.019*si)/.024)*back;
  }
  folds+=.0032*sin(9*angle+q+2*b)*(.52+.58*pull)+.0035*cos(4*angle+q)*sin(7*b+q);
  folds-=.004*gaussian((b-.789)/.054);
  folds+=.0071*tuck((b-.215+.109*out+.026*cos(angle+q))/.043)*back;
  // The side seam pushes the fabric outward. The pressed front is
  // longer and smoother than the folds caught below the kneecap.
  folds+=.0027*gaussian((out-1.)/.023)*smooth((.94-b)/.176);
  double r=.066+.036*(1.-smooth(b*2.34))+.009*gaussian((b-.665)/.121)+.009*smooth((b-.844)/.14)+folds;
  double rx=r+.0091*pull+.009*gaussian((b-.172)/.153);
  V leg=axis({rx*co,-.007+.014*co*smooth((b-.94)/.059),r*.944*si});
  double join=smooth((v+.066)/.206);
  if(join>=1.)return leg;
  double seat=gaussian((v+.015)/.127);
  double crease=gaussian(si/.126);
  double weight=gaussian((v-.029-.036*co)/.124);
  double cut=.113+.028*seat+.0091*back*weight-.0104*back*crease*seat;
  double x=-co*cut-.009*back*weight;
  double z=side*(out>0?(.158+.032*seat)*out:-.0041+.0029*out);
  double y=-.891*v+.0042*cos(3*angle+.1*q)+.012*back+.009*seat*co;
  x+=-.0058*tuck((v+.049+.057*out)/.018)*back+.0027*cos(q+angle*8+v*14);
  // Small overlap along the medial cut closes the fork under load.
  if(out<=0)z+=.0013*side*(1.-co*co);
  V top=pelvis+V{x,y,z};
  return mix(top,leg,join);
 };
 fifty::Draped dx50(m,8+(side>0),16,24,true,false,patternBase);
#ifdef BAKE50
 return;
#endif
 auto pattern=[&](double u,double v){
  double ease=porter?1.-.94*gaussian((1.149*v-.649)/.158):1.;
  V p=patternBase(u,v)+dx50(u,v)*ease;
  if(fifty::current.id==19){
   // Compress cloth against the bench, easing off at the front lip.
   double seat=smooth((.229-p.x)/.065)*smooth((.49-v)/.16);
   double d=p.y-.406-.032*gaussian((p.x+.051)/.107);
   p.y+=seat*(.406+.5*(d+sqrt(d*d+.000009))-p.y);
  }
  return p;
 };
 constexpr int n=40,h=57;
 if(porter)m.seam(int(m.verts.size()),n+1,h+1);
 m.surface(n,h,c,21,pattern,true,true);
 fabric(m,n,h,.507,1.034,living_fibres::worsted,q,c,true);
 m.sweep(43,.00167,tint(c,.695),21,[&](double v){
   return pattern(side>0?.247:.753,.017+.957*v);
 },4,Z);
}
inline void waist(Mesh&m,V centre,C col,double phase){
 auto cloth=[&](double u,double v){
  double a=tau*u;
  double r=.0032*sin(5*a+phase)+.0024*sin(11*a+v*2.1);
  return centre+V{(.137+r-.009*v)*cos(a)-.006,.068+.052*v+.005*sin(2*a+phase),(.181+r-.008*v)*sin(a)};
 };
 m.surface(60,6,tint(col,.938),21,cloth);
 for(double v:{.075,.9}){
  m.sweep(52,.00136,tint(col,1.157),21,[&](double u){return cloth(u,v);},4,Y);
 }
 // Rear cinch and small dull buckle under the brace buttons.
 for(int s:{-1,1}){
  m.surface(4,13,tint(col,.833),21,[&](double u,double v){
   return cloth(.5+s*(.125-.119*v),.25+.476*u)+V{-.0035,0,0};
  },false);
 }
 V p=cloth(.5,.501)-X*.007;
 for(int k:{-1,1}){
  m.rod(p+Z*(.018*k)-Y*.014,p+Z*(.018*k)+Y*.014,.0021,0x76624b,5,7);
  m.rod(p+Y*(.014*k)-Z*.018,p+Y*(.014*k)+Z*.018,.0021,0x76624b,5,7);
 }
}
inline V heel(double a){return {-.035+.036*cos(a),-.082,.044*sin(a)};}
inline V sole(double a,double v,bool skirt){
 double x=.064+.139*cos(a),wear=smooth((x-.123)/.067);
 double w=.049+.0046*sin(2*a+.37)+.0027*v;
 return {(skirt?.919:1.)*x,-.082+.012*v+.0055*wear+.0051*gaussian((x-.017)/.034),w*sin(a)};
}
inline void boot(Mesh&m,double q,int side,bool skirt){
 const double size=skirt?.919:1.;
 // A low stacked heel, thin welt and almond toe with a boot opening.
 auto instep=[&](double u,double v){
  constexpr Ring shape[]={{-.075,.135,.048,.062},{-.062,.139,.051,.064},{-.046,.132,.050,.064},
   {-.034,.117,.048,.052},{-.012,.087,.046,.024},{.011,.058,.039,.004},
   {.032,.042,.038,0},{.049,.039,.036,-.002},{.063,.034,.034,-.004}};
  double a=tau*u;
  auto r=section(shape,-.075+v*.138);
  double tip=.5+.5*cos(a);
  double crimp=.0036*tuck((v-.392-.044*sin(a+q))/.045)*tip;
  double trim=.99+.073*cos(2*a)-.209*pow(tip,7);
  return V{size*(r.x+(r.rx+crimp)*cos(a)),r.y+.0048*pow(tip,6)*(1.-v),
           (r.rz+.6*crimp)*sin(a)*trim+.0036*side*tip};
 };
 m.surface(40,23,skirt?0x382e25:0x35291f,24,instep,true,true);
 auto sole=[&](double u,double v){
  return cutting::sole(tau*u,v,skirt);
 };
 m.surface(40,3,0x241c16,24,sole,true,true);
 m.sweep(40,.0021,0x5b4932,24,[&](double u){return sole(u,.901);},5,Y);
 // The heel bears first and compresses at the back corner.
 m.surface(24,3,0x2a211a,24,[&](double u,double v){
  return heel(tau*u)+Y*(.014*v);
 },true,true);
 for(int j=0;j<4;j++){
  m.sweep(10,.00132,0x514235,24,[&](double u){
   return instep(.983+.034*u,.389+j*.055)+V{.0017,0,0};
  },5,Y);
 }
}
}
