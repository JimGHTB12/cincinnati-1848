#pragma once
#include "textile.hpp"
namespace hero {
inline void frock(Mesh&m,V pelvis,C c,double t,double q,double a,double walk,bool seated,double balance){
 for(int s:{-1,1}){
  double phase=a+(s>0?pi:0),rise=walk*max(0.,cos(phase-.12));
  double len=seated?.238:.517+.036*sin(q)+.021*s*cos(q);
  auto cut=[&](double u,double h){
   double opening=.089+.075*(s<0)+h*(.233+.743*rise+.162*walk)+1.067*seated*smooth(h);
   double vent=.012+smooth(h)*(.059+.093*walk+.036*sin(q+phase)*walk);
   double angle=s*(opening+(pi-opening-vent)*(s>0?u:1-u));
   double front=cos(angle),lat=sin(angle);
   double seam=abs(angle)-2.42-.086*h*sin(phase+q);
   double dr=.019*(.44+.56*h)*(tuck(seam/.127)+.68*tuck((seam-.256)/.092))
      +.0063*sin(7*angle+q+.58*sin(6*h+q))+.0037*sin(13*angle+1.36*h+q)
      +.008*tuck((h-.24-.089*sin(angle*2+q))/.106);
   double x=(.141+.061*sqrt(h)+dr)*front-.038*h;
   x+=h*h*(.084*walk*sin(phase+.19)*abs(lat)-.068*walk-.061*seated);
   double z=(.162+.065*sqrt(h)+dr)*lat+.032*balance*h+.053*rise*lat*h;
   double y=.166-h*len+.071*h*pow(max(0.,front),4)+.019*rise*h+.009*h*sin(3*angle+q);
   return V{x,y+.11*seated*h*max(0.,front),z};
  };
  fifty::Draped dx50(m,1+(s>0),19,18,false,false,[&](double u,double h){return pelvis+cut(u,h);});
#ifdef BAKE50
  continue;
#endif
  FabricGrid grid(20,14,false,cut);
  grid.drape(t,phase,walk,q,[&](V&p,V,double h,double ang){
   if(p.y>-.048)ellipseStop(p,.147,.191,0,0);
   if(!seated&&p.y<.05){
    double dx=walk*.206*cos(ang)*smooth((.05-p.y)/.418);
    ellipseStop(p,.116-.016*h,.106-.013*h,dx,.093*s);
   }
   if(seated)p.y=max(p.y,-.104);
  });
  auto panel=[&](double u,double v){
   V p=mix(grid(u,1-v),cut(u,1-v),dx50.amount)+dx50(u,1-v);
   double crease=.0036*sin(49*u+3*v+q)*sin(4*v+.83)+.0026*sin(77*u+q-3*v);
   if(fifty::current.id==32){
    // Move the split panels independently, including their sewn edges.
    // The back vent opens behind the retreating thigh. Drag increases
    // with distance from the waist and the flap follows the knee.
    double h=1.-v,free=smooth((h-.265)/.735);
    double back=smooth((.052-p.x)/.221);
    double swing=cos(phase-.68-.61*h),out=.5-.5*swing;
    double fan=(.009+.029*out)*back+.007*out;
    p.x+=free*(-.024+.041*swing-.022*back*out);
    p.z+=free*(s*fan+.024*sin(a-1.78));
    p.y+=free*(.029*out+.013*back*sin(phase-1.26));
    // The swinging forearm brushes the side panel against the hip.
    // Leave the lower back vent free to flare behind the hand.
    double excess=max(0.,s*p.z-.143);
    double underArm=smooth((.322+p.x)/.189)*smooth((.925-h)/.187);
    p.z+=s*underArm*(.062*tanh(excess/.062)-excess);
   }
   return pelvis+p+V{p.x,0,p.z}.unit()*crease;
  };
  m.surface(54,35,c,wool,panel,false);
  fabric(m,54,35,.616,len,living_fibres::worsted,q+s,c);
  m.sweep(52,.0029,tint(c,.76),wool,[&](double u){return panel(u,.002);},5,Y);
  for(double u:{.001,.999})m.sweep(28,.0024,tint(c,.739),wool,[&](double v){return panel(u,v);},5);
  m.oval(panel(s>0?.814:.186,.913)-X*.003,{.005,.01,.01},0x463a30,24,10,6);
 }
}
// Street skirt. Keep the gathered waist and baked high folds but drive
// the lower panel from the same two solved legs that place the boots.
// A periodic arc sampled once at the selvage supports shell, braid and
// lining together. It has no discontinuity at the pattern cut.
struct StrideLeg {V knee,heel,toe;};
inline void walkingSkirt(Mesh&m,V pelvis,C dye,double q,double a,
                         const StrideLeg* legs,const fifty::Draped& cloth){
 constexpr int n=176,rows=49,roll=6,liningRows=23;
 constexpr double edgeRadius=.0034;
 auto shape=[&](double u,double h){
  double th=tau*u,x=cos(th),z=sin(th);
  double fall=pow(sin(1.37*h),.79),free=smooth((h-.31)/.69);
  double drag=.044*h*h*sin(a-1.48)+.012*h*sin(2*a-.83);
  double phi=th+.036*sin(3*th+q)+.026*sin(2*th+4*h)+.041*free*sin(a-.77-h);
  double pleat=(.011+.009*h)*cos(12*phi+q+.53*sin(4*h+th))
              +.010*sin(7*phi-2*h)+.005*cos(19*phi-4*h+q);
  // Broad folds pulled diagonally from the hand to the moving knee.
  double ripple=h-.078*cos(2*th+q)-.043*sin(th-a);
  pleat+=.014*tuck((ripple-.672)/.078)+.008*tuck((ripple-.468)/.064)
        +.007*sin(9*th+.7*sin(4*th+q)+3.8*h)*fall+.008*cos(6*th+7*h-a)*free;
  double hip=gaussian((h-.067)/.094);
  double x0=(.136+.302*fall+pleat+.018*hip)*x-.051*h;
  double z0=(.155+.251*fall+pleat+.028*hip)*z+drag;
  double lift=0;
  for(int j=0;j<2;j++){
   double side=j?1.:-1.,phase=a+j*pi;
   const auto& leg=legs[j];
   double front=smooth((x+.12)/.96)*gaussian((z-side*.28)/.504);
   double reach=smooth((leg.knee.x-pelvis.x-.049)/.272);
   double advance=smooth((leg.toe.x-pelvis.x-.187)/.269);
   double knee=gaussian((h-.613)/.201)*reach;
   // The toe arrives after the knee. The edge carries on past it.
   double sweep=pow(.5+.5*cos(phase-.31),5.);
   double kick=front*(.097*knee+free*(.077*advance+.043*sweep));
   x0+=kick;
   z0+=side*.214*kick;
   double rear=smooth((-x+.03)/.76)*gaussian((z-side*.31)/.57);
   double trailing=smooth((pelvis.x-leg.heel.x-.156)/.218);
   x0-=.054*rear*trailing*free;
   double gather=pow(.5+.5*cos(phase-tau*.448),3.);
   // Cloth brushes the loaded heel in late stance. The short opening
   // travels round the back rather than lifting the whole circumference.
   double turn=.593+.093*side+.176*sin(phase-tau*.41);
   double brush=gaussian((z-turn)/.32)*smooth((-x+.13)/.56);
   lift+=.017*front*sweep+(.079+.004*side)*brush*gather*(.49+.51*trailing);
  }
  V fine=cloth(u,h)*(.31-.27*free);
  return V{pelvis.x+x0+fine.x,lift,pelvis.z+z0+fine.z};
 };
 // Smooth a short arc over the stones. Use a compact maximum envelope
 // to bridge joints rather than printing every raster cell on the hem.
 array<double,n> floor,level;
 for(int i=0;i<n;i++){
  double u=double(i)/n;
  V p=shape(u,1.);p.y=0.;
  V outward=Y.cross(shape(u+.0005,1.)-shape(u-.0005,1.)).unit();
  // Check the full rolled edge. The far side can lie on the next
  // paving sample even when the outside of the skirt clears a joint.
  double base=-1.;
  for(int j=0;j<=roll;j++){
   double b=pi*j/roll;
   V w=m.root(p+outward*(edgeRadius*(cos(b)-1.)));
   double road=max(support::patch(w.x,w.z),support::patch(float(w.x),float(w.z)));
   base=max(base,(road-w.y)/m.root.j.y+edgeRadius*(sin(b)-1.));
  }
  floor[i]=base;
 }
 for(int i=0;i<n;i++){
  double top=floor[i];
  for(int j=-4;j<=4;j++)top=max(top,floor[(i+j+n)%n]-.00073*j*j);
  double th=tau*i/n;
  level[i]=top+.0087+.0026*sin(7*th+q)+.0019*cos(4*th-a)
          +shape(double(i)/n,1.).y;
 }
 auto panel=[&](double u,double v){
  double h=1.-v,th=tau*u;
  V p=shape(u,h);
  double w=fract(u)*n;int i=int(w);
  auto hem=[&](int k){return level[(i+k+n)%n];};
  double edge=fifty::Draped::cubic({0,hem(-1),0},{0,hem(0),0},{0,hem(1),0},{0,hem(2),0},w-i).y;
  double bias=.011*sin(4*th+q+2*h)+.007*cos(6*th-3*h-a)+.007*sin(2*a-th-1.3);
  p.y=(pelvis.y+.169)*v+edge*h+sin(pi*h)*bias;
  return p;
 };
 int shell=m.verts.size();
 m.seam(shell,n+1,rows+1);
 m.surface(n,rows,dye,wool,panel);
 fabric(m,n,rows,2.62,1.047,living_fibres::plain_wool,q,dye);
 // One continuous return under the facing shares both boundary rings.
 // The braid above it is woven into the coloured rows of the panel.
 // No overlapping pipes, caps or inset facets along the visible edge.
 auto facing=[&](double u,double v){
  V p=panel(u,0.);
  V outward=Y.cross(panel(u+.0005,0.)-panel(u-.0005,0.)).unit();
  double b=pi*(1.-v);
  return p+outward*(edgeRadius*(cos(b)-1.))-Y*(edgeRadius*sin(b));
 };
 int fold=m.verts.size();
 m.seam(fold,n+1,roll+1);
 m.surface(n,roll,tint(dye,.947),wool,facing);
 int lining=m.verts.size();
 m.seam(lining,n+1,liningRows+1);
 m.surface(n,liningRows,0x917655,linen,[&](double u,double v){
  double h=1.-v;
  V p=panel(u,.888*h)-pelvis;
  V inner=pelvis+V{p.x*.884,p.y,p.z*.881};
  return mix(facing(u,0.),inner,smooth(h/.081));
 });
 for(int i=0;i<=n;i++){
  m.tangentSeams.emplace_back(shell+i,fold+roll*(n+1)+i);
  m.tangentSeams.emplace_back(fold+i,lining+liningRows*(n+1)+i);
 }
}
inline void dressSkirt(Mesh&m,V pelvis,C c,double t,double q,double a,double walk,const StrideLeg* legs){
 double lag=walk*.058*sin(a-.79);
 auto cut=[&](double u,double h){
  double th=tau*u,side=sin(th),front=cos(th);
  double spread=pow(sin(h*1.37),.749);
  double pinch=bump((th-1.116)/.55,(h-.492)/.49);
  double phi=th+.044*sin(3*th+q)+.029*sin(7*th+q)+.034*sin(4*h+2*th+q);
  double dr=(.014+.019*h)*(.71*cos(15*phi+q)+.37*sin(21*phi+.77*q))
    +.01*cos(8*phi+q)+.009*sin(6*phi+7*h+q)-.051*pinch
    +.019*tuck((h-.307-.27*abs(th-1.116))/.059)*pinch;
  double x=(.134+.337*spread+dr)*front-.091*h+.036*walk*h*h*abs(cos(a-.24));
  double z=(.15+.298*spread+dr)*side+.81*lag*h*h;
  double y=.169-1.044*h+.071*pinch+.024*h*gaussian((th-1.116)/.423)
    +h*h*(.014*sin(5*phi+q)+.027*walk*cos(2*a-.58)+.018*walk*cos(2*a-1.73)*front);
  return V{x,y,z};
 };
 fifty::Draped dx50(m,0,62,26,true,false,[&](double u,double h){return pelvis+cut(u,h);});
#ifdef BAKE50
 return;
#endif
 if(fifty::current.id==31){
  walkingSkirt(m,pelvis,c,q,a,legs,dx50);
  return;
 }
 FabricGrid grid(60,22,true,cut);
 grid.drape(t,a,walk,q,[&](V&p,V,double h,double){
  // Petticoat and pelvis form the unilateral contact boundary.
  double f=pow(sin(h*1.37),.76);
  ellipseStop(p,.129+.269*f,.151+.232*f,-.074*h,0);
  p.y=max(.016-pelvis.y,p.y);
 });
 auto layer=[&](double u,double v){
  double th=tau*u,h=1-v;
  double folds=.008*cos(43*th+q+.9*sin(7*h))*gaussian(h/.193)
    +.0061*sin(28*th+q+2*h+sin(4*th))+.0047*cos(17*th-3*h+q)
    +.006*tuck((h-.863+.037*sin(2*th+q))/.038);
  return pelvis+(mix(grid(u,h),cut(u,h),dx50.amount)+dx50(u,h))+V{cos(th),0,sin(th)}*folds;
 };
 m.surface(176,49,c,wool,layer);
 fabric(m,176,49,2.62,1.047,living_fibres::plain_wool,q,c);
 auto lining=[&](double u,double v){
  V p=layer(u,.012+.88*v)-pelvis;
  return pelvis+V{p.x*.883,p.y+.006*cos(tau*32*u),p.z*.886};
 };
 m.surface(88,23,0xb5a381,linen,lining);
 for(double v:{.002,.032,.072})m.sweep(174,v==.002?.004:.0021,tint(c,v==.002?.639:.827),wool,[&](double u){return layer(u,v);},5,Y);
 m.sweep(98,.0032,0x897658,linen,[&](double u){return lining(u,0);},5,Y);
}
}
