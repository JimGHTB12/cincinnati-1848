#pragma once
// Compression folds are ridges paired with a tighter occluded valley. Their
// axes follow seams and joint bends rather than horizontal bands in world Y.
inline double tuck(double z){return gaussian(z)-.72*gaussian(1.36*(z-1.2));}
constexpr int wool=21,linen=22,hideMat=23,tack=24,lacquer=25;
void garmentCode(Mesh&m,int begin,int kind){
 for(int i=begin;i<int(m.kinds.size());i++)if(m.kinds[i]==10)m.kinds[i]=kind;
}
void bodice(Mesh&m,Person p,double q,C c,bool woman){
 bool white=p.dress==LINEN;
 const bool carter=p.id==19;
 double answer=carter?::carter::Motion(true,fifty::current.time).follow:0.;
 constexpr Ring torso[]={{-.005,.139,.179,-.002},{.044,.15,.188,-.005},
 {.106,.144,.177,.006},{.175,.131,.154,.002},{.239,.119,.152,.003},
 {.322,.128,.168,.007},{.392,.137,.179,.005},{.452,.132,.188,.001},
 {.506,.116,.2,-.008},{.534,.094,.176,-.003},{.563,.082,.115,0},{.577,.069,.068,.002}};
 auto patternBase=[&](double u,double v){
  double th=tau*u,y=v*.582-.005;
  auto r=section(torso,y);
  double side=sin(th),front=cos(th),waist=gaussian((y-.154)/.107);
  double mass=.94+.112*rand01(p.id*37);
  double cuts=.0027*sin(9*th+q+v*5)+.0015*sin(17*th-2*cos(7*v)+q);
  cuts+=.0071*tuck((y-.124-.042*side-.031*front)/.021)*abs(side)
       +.0056*tuck((y-.179+.022*sin(3*th+q))/.016)*waist
       +.0053*tuck((y-.304-.103*abs(side))/.021)*abs(side)
       -.008*gaussian((abs(side)-.54)/.151)*gaussian((y-.445)/.094)*max(0.,-front);
  if(white)cuts+=.0063*sin(13*th+q+sin(6*v))*waist+.005*cos(21*th+v*6)*gaussian((y-.452)/.138);
  if(carter){
   // Linen hangs from the shoulder and collects at the seated waist.
   // Ease out the stiff horizontal tube rings before putting in the
   // asymmetric folds pulled taut by the rein arm.
   double strain=y-.217-.064*side+.043*front+.017*sin(3*th+q)-.021*answer;
   double gather=gaussian((y-.281)/.186);
   cuts=.42*cuts+.0067*tuck(strain/.039)+.0049*tuck((strain-.109-.043*front)/.031)
        +gather*(.0063*sin(6*th+3.2*v+q+.53*sin(6*v))+.0032*cos(11*th-3*v+q))
        -.0053*bump((y-.397-.048*side)/.062,(front+.72)/.23);
  }
  if(woman)cuts+=.021*bump((abs(side)-.43)/.38,(y-.378)/.064)*max(0.,front)-.012*waist;
  double x=r.x+(r.rx*mass+cuts)*front;
  x-=.009*gaussian((y-.392)/.109);
  double z=(r.rz*(.974+.047*sin(q))+cuts)*side;
  if(carter){
   // Tuck the lower shirt inside the trouser band as he folds forward.
   double tuck=1.-smooth((y-.056)/.127);
   x*=1.-.38*tuck;
   z*=1.-.33*tuck;
  }
  return V{x,y+.008*side*gaussian((y-.46)/.142)*cos(q),z};
 };
 int first=m.faces.size();
 fifty::Draped dx50(m,4,24,16,true,white,patternBase);
#ifdef BAKE50
 return;
#endif
 auto pattern=[&](double u,double v){
  V p=patternBase(u,v)+dx50(u,v)*(carter?.36:1.);
  if(carter)p.y+=(.074+.021*answer)*smooth((.384-v)/.384);
  if(fifty::current.id==32){
   // Carry the jacket front under the sewn waist of the coat tails.
   double under=smooth((.315-v)/.218);
   p.x*=1.-.217*under;
   p.z*=1.-.25*under;
  }
  return p;
 };
 if(carter){
  constexpr int n=96,h=68;
  m.seam(m.verts.size(),n+1,h+1);
  m.softPatch(m.verts.size(),(n+1)*(h+1),m.faces.size(),2*n*h);
  m.surface(n,h,c,linen,pattern,true,true);
  // Flax slubs are resolved in the material. Avoid a second per-face
  // luminance step across every triangle on this pale, backlit shirt.
  for(int side:{-1,1}){
   // Narrow braces lie on the moving shirt all the way over the yoke.
   m.surface(6,80,0x5a4938,22,[&](double u,double v){
    double w=.178+.755*sin(pi*v);
    double a=pi*.5-pi*.5*tanh((.5-v)*16.);
    a=.69+a*(1.-1.38/pi)+.102*sin(tau*v);
    double th=side*(a+(u-.5)*.174);
    V p=pattern(th/tau,w);
    return p+V{cos(th),0,sin(th)}*(.003+.0014*sin(pi*u));
   },false);
  }
  return;
 }
 m.surface(56,39,c,white?linen:wool,pattern,true,true);
 fabric(m,56,39,.982,.58,white?living_fibres::flax:living_fibres::worsted,q,c,true);
 // A slightly darker compressed waist under a belt or coat seam.
 for(int j=0;j<39;j++)for(int i=0;i<56;i++){
  double fade=1-.089*gaussian((j-6)/2.)-.092*gaussian((j-33)/2.)*abs(sin(tau*i/56));
  for(int k:{0,1}){
   RGB &rgb=m.colors[first+2*(56*j+i)+k];
   rgb.r*=fade;rgb.g*=fade;rgb.b*=fade;
  }
 }
 if(!white)for(double u:{.405,.5,.595}){
  m.sweep(18,.00165,tint(c,.73),wool,[&](double v){return pattern(u+.016*cos(v*pi)*sin(tau*u),.196+.697*v)-X*.001;},5);
 }
}
void frock(Mesh&m,V pelvis,C c,double t,double q,double a,double walk,bool seated,double balance){
 // Split back and asymmetric front quarters. Each half follows its own thigh.
 double waft=.007*response(t*2.53+q,2.53,4.6);
 for(int side:{-1,1}){
  const double s=side;
  double phase=a+(side==1?pi:0);
  double kick=walk*response(phase+.86,5.1,8.4,.36);
  auto panel=[&](double u,double v){
   double h=1-v,drop=smooth(h),rise=walk*max(0.,cos(phase-.148));
   double lead=.075+.085*(side<0)+h*(.268+.828*rise+.125*walk);
   if(seated)lead+=1.047*drop;
   double vent=.012+drop*(.061+.06*walk+.046*sin(q+phase)*walk);
   double theta=(lead+(pi-lead-vent)*(side>0?u:1-u))*s;
   double az=abs(theta),front=cos(theta),lat=sin(theta);
   double pleats=tuck((az-2.337-.074*h*sin(phase+q))/.102)
             +.63*tuck((az-2.579-.036*sin(3*h+q))/.066);
   double radial=.0055*sin(7*theta+q+.58*sin(6*h+q))+.0033*sin(13*theta+1.36*h+q);
   radial+=.021*pleats*(.31+.69*h)+.009*tuck((h-.24-.089*sin(theta*2+q))/.106);
   double x=(.136+.065*sqrt(h)+radial)*front-.023*drop;
   double z=(.157+.062*sqrt(h)+radial)*lat;
   x+=h*h*(.118*kick*abs(lat)-.067*walk+waft);
   x+=.056*rise*h*max(0.,front);
   z+=.036*balance*h+.021*h*sin(t*1.76+q+2*theta)+.059*rise*lat*drop;
   double len=seated?.228:.514+.038*sin(q)+.019*s*cos(q);
   double y=.166-h*len+.072*h*pow(max(0.,front),4)+.023*rise*drop+.015*radial;
   if(seated){y+=.108*drop*max(0.,front);x-=.06*h;}
   return pelvis+V{x,y+.009*drop*sin(3*theta+q),z};
  };
  m.surface(56,24,c,wool,panel,false);
  fabric(m,56,24,.625,.511,living_fibres::worsted,q+s,c);
  m.sweep(46,.003,tint(c,.736),wool,[&](double u){return panel(u,.005);},5,Y);
  for(double u:{.002,.998})m.sweep(19,.0028,tint(c,.71),wool,[&](double v){return panel(u,v);},5);
  V button=panel(side>0?.819:.181,.918);
  m.oval(button-X*.005,{.005,.011,.011},0x473c32,24,10,6);
 }
}
void dressSkirt(Mesh&m,V pelvis,C c,double t,double q,double a,double walk){
 // Narrow gauged waist, broad petti­coat dome. Hand gathers the right panel
 // slightly above the hem, the other half sweeps through a longer arc.
 double gust=.013*response(t*2.32+q,2.32,4.4);
 double bob=.027*walk*cos(2*a-.58);
 double lag=.059*walk*response(a+.04,5.9,7.2,.47);
 double freeEdge=.026*walk*response(2*a-.48,11.8,9.4,.42);
 auto pattern=[&](double u,double v){
  double h=1-v,th=tau*u,side=sin(th),front=cos(th);
  double spread=pow(sin(h*1.37),.74);
  double pinch=bump((th-1.116)/.61,(h-.492)/.49);
  double phi=th+.052*sin(th*3+q)+.035*sin(th*7+q)+.038*sin(h*4+2*th+q)+.07*h*lag;
  double gauging=.0071*cos(47*th+q)*gaussian(h/.164);
  double pinchFold=.016*tuck((h-.307-.27*abs(th-1.116))/.059)*pinch;
  double dr=gauging+pinchFold+(.016+.019*h)*(.713*cos(16*phi+q)+.387*sin(23*phi+.77*q));
  dr+=.012*cos(9*phi+q+freeEdge*9)+.009*sin(6*phi+7*h+q)+.008*tuck((h-.86+.06*sin(2*phi+q))/.032);
  dr-=.059*pinch;
  double x=(.129+.347*spread+dr)*front-.093*h;
  x+=h*h*(gust+freeEdge+.028*walk*abs(cos(a-.24)))+.039*lag*side;
  double z=(.142+.302*spread+dr)*side+.83*lag*h*h+.008*h*sin(1.93*t+q);
  double y=.169-h*1.045+.067*pinch+.027*h*gaussian((th-1.116)/.423)
           +h*h*(.015*sin(phi*5+q)+bob+.022*walk*cos(2*a-1.73)*front);
  return pelvis+V{x,y,z};
 };
 m.surface(160,42,c,wool,pattern);
 fabric(m,160,42,2.56,1.054,living_fibres::plain_wool,q,c);
 for(double v:{.004,.035,.074})m.sweep(156,v==.004?.0047:.0022,tint(c,v==.004?.66:.863),wool,[&](double u){return pattern(u,v);},6,Y);
}
