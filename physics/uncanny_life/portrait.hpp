#pragma once
// Frozen face31.hpp SHA256 b81d3325651592033546a31c229e2a28feb880950a154f22b4d7858b0e28ba64
#include "face31.hpp"
// A small closed, unwrapped cloth grid. Integrate a fixed interval of the
// movement before every shutter sample, so samples in either order agree.
// The tucked waistband, yoke and pulley of each brace carry the weight.
namespace life28 {
struct Pullover {
 static constexpr int n=40,m=19,N=n*(m+1);
 struct Node{V rest,p,old,normal;double mobility,along,up,warp,seat;};
 array<Node,N> node;
 static int index(int i,int j){return n*j+(i+n)%n;}
 Pullover(double t,double phase,int id){
 constexpr Ring cut[]={{-.016,.127,.165},{.043,.136,.174},{.07,.146,.186},{.092,.151,.185},
 {.131,.146,.177},{.228,.132,.163},{.31,.137,.173},{.387,.141,.184},
 {.444,.138,.192},{.479,.124,.204},{.506,.109,.203},{.53,.092,.174},
 {.546,.081,.127},{.557,.073,.089},{.566,.068,.068}};
 for(int j=0;j<=m;j++){
 double v=double(j)/m,y=.067+.471*v;
 Ring r=section(cut,y);
 for(int i=0;i<n;i++){
 Node &a=node[index(i,j)];
 double angle=tau*i/n,side=sin(angle),front=cos(angle);
 a.normal={front,0,side};a.rest={r.rx*front,y,r.rz*side};
 double brace=gaussian((abs(side)-.519-.211*v)/.102)*smooth((front+.081)/.42);
 double gather=.0071*sin(9*angle+phase+sin(4*angle)+v*1.138)
 +.0034*cos(14*angle-2.45*v+.66*phase);
 a.mobility=smooth(v/.14)*smooth((1-v)/.19)*(1-.79*brace);
 a.p=a.old=a.rest+a.normal*(gather*a.mobility);
 a.seat=smooth((abs(side)-.35)/.64)*smooth((v-.149)/.64);
 }
 }
 for(int j=0;j<=m;j++)for(int i=0;i<n;i++){
 Node &a=node[index(i,j)];
 auto length=[&](int x,int z){return (node[index(x,z)].rest-a.rest).length();};
 a.along=length(i+1,j)*1.045;
 if(j<m){a.up=length(i,j+1)*1.032;a.warp=length(i+1,j+1)*1.033;}
 }
 auto constrain=[](Node&a,Node&b,double length,double stiffness){
 V d=b.p-a.p;
 double q=a.mobility+b.mobility;
 if(q<1.e-8)return;
 V correction=d*(stiffness*(1-length/max(d.length(),.0002))/q);
 a.p=a.p+correction*a.mobility;b.p=b.p-correction*b.mobility;
 };
 // A short Verlet simulation with structural and bias constraints. Cloth
 // settles towards the body, then the moving armhole lifts and unloads it.
 constexpr double dt=1./72.;
 for(int step=0;step<25;step++){
 double time=t-(24-step)*dt;
 double arm=id==28?gestures::Action(28,time).heave:
 id==37?gestures::cue(time,35.72,38.84,.72,1.18):sin(time*3.94+phase);
 double toss=id==28?gestures::cue(time,19.21,20.47,.439,.552):0.;
 double gust=sin(4.37*time+phase)+.44*cos(8.21*time+phase);
 for(auto&a:node){
 V p=a.p;
 double gap=(p-a.rest).dot(a.normal);
 double side=a.normal.z;
 V tow=V{.019*arm+.038*toss,.026*arm*side+.029*toss,-.017*arm}*a.seat;
 V acc=V{.91*gust,-9.80665,-1.61-.74*gust}+(tow+a.rest-p)*535.;
 // Body collision over the ribs and under the brace.
 if(gap<-.004)acc=acc-a.normal*(2890.*(gap+.004));
 a.p=p+((p-a.old)*.867+acc*(dt*dt))*a.mobility;
 a.old=p;
 }
 for(int pass=0;pass<3;pass++)for(int k=0;k<N;k++){
 int h=(pass&1)?N-1-k:k,i=h%n,j=h/n;
 Node &a=node[h];
 constrain(a,node[index(i+1,j)],a.along,.55);
 if(j<m){
 constrain(a,node[index(i,j+1)],a.up,.73);
 constrain(a,node[index(i+1,j+1)],a.warp,.176);
 }
 }
 }
 }
 V offset(double a,double h)const{
 double x=fract(a/tau)*n,y=m*sat((h-.067)/.471);
 int i=int(x),j=min(int(y),m-1);
 auto d=[&](int u,int v){const Node& p=node[index(u,v)];return p.p-p.rest;};
 // Cubic interpolation preserves smooth normals at the simulation knots.
 auto interp=[](V a,V b,V c,V d,double u){
 return b+(c-a)*(.5*u)+(a*2-b*5+c*4-d)*(.5*u*u)+(b*3-a-c*3+d)*(.5*u*u*u);
 };
 auto row=[&](int v){v=clamp(v,0,m);return interp(d(i-1,v),d(i,v),d(i+1,v),d(i+2,v),x-i);};
 return interp(row(j-1),row(j),row(j+1),row(j+2),y-j);
 }
};
}

// Include after living_city/portrait.hpp, in the eye-line frame (+X forward).
namespace life28 {
inline C color(C a,C b,double t){
 auto channel=[&](int k){return C(((a>>k)&255)*(1-sat(t))+((b>>k)&255)*sat(t)+.5)<<k;};
 return channel(0)|channel(8)|channel(16);
}
inline RGB packed(C c){return {uint8_t(c>>16),uint8_t(c>>8),uint8_t(c)};}
// The yawl centre tracks in source seconds. Anchor the glance to
// the boat, so a reframed insert still shares the wide shot's eye line.
inline V yawlTarget(double t){return {50.4974-1.166*(t-20.),1.155,30.4971-.166*(t-20.)};}
// Match living_city/contacts.py::carriage on the constant-speed landing
// interval. The near horse's poll is the line of sight after the hoof cue.
inline V pollTarget(double t){
 auto station=[](double time){
 double d=time-7.5;
 return 1.22*d+.047*sin(2.1*d)+.12*sin(.77*d);
 };
 return {-38.93+station(t)-station(42.),15.37,-107.44};
}
inline double notice(const Person&p,double t){
 return p.id==20?gestures::cue(t,41.46,44.39,.59,.82):
 p.id==21?gestures::cue(t,42.07,44.98,.64,.86):0.;
}
// Remember the chest frame before the final eye or line-following cue.
struct AtlasFrame{Basis chest;int id=-1;};
inline thread_local AtlasFrame atlas;
inline void attend(const Mesh&m,const Person&p,double t,double turn,double&glance,double&nod){
 atlas={m.root,p.id};
 if((p.id==20||p.id==21)&&t>39.12&&t<45.16&&abs(m.root.o.z+94.)<3.){
 double partner=p.id==20?gestures::cue(t,39.29,41.78,.68,.464):gestures::cue(t,39.68,42.39,.49,.58);
 glance+=(p.id==20?.682:-.331)*partner;
 nod+=(p.id==20?.116:-.071)*partner;
 V origin=m.root({.023,.699,0});
 V d=(pollTarget(t)-origin).unit();
 double x=d.dot(m.root.i),y=d.dot(m.root.j),z=d.dot(m.root.k);
 // Let the eyes lead into the turn; avoid rotating the neck beyond
 // the range left after torso counterrotation.
 double w=notice(p,t);
 double theta=clamp(atan2(z,x),-1.145,.987);
 glance+=(theta+.51*turn-glance)*w;
 nod+=(atan2(y,hypot(x,z))-nod)*w;
 return;
 }
 if(p.id!=28||t<=18.41||t>=19.99)return;
 V origin=m.root({.023,.699,0});
 if((origin-V{38.857,6.5,18.48}).length()>2.)return;
 V target=(yawlTarget(t)-origin).unit();
 double x=target.dot(m.root.i),y=target.dot(m.root.j),z=target.dot(m.root.k);
 double angle=atan2(z,x),pitch=atan2(y,hypot(x,z));
 double f=gestures::cue(t,18.41,19.99,.535,.483);
 glance+=(angle+.51*turn-glance)*f;
 nod+=(pitch-nod)*f;
}
struct Head {
 FaceShape f; double q,t,look,age,open,smile,alert=0.,part=0.;bool female;
 Head(Person p,double time,bool woman):f(p.id,time,woman),q(f.q),t(time),
 look(p.id==28?gestures::cue(t,18.33,21.66,.36,.68):0.),age(.45+.46*f.age),
 open(f.blink*(1-.14*look)),smile(.0012*sin(2.19*t+q)+.0011*look),female(woman){
 double exchange=p.id==20?gestures::cue(t,39.54,41.49,.31,.148):
 p.id==21?gestures::cue(t,41.16,42.17,.21,.164):0.;
 alert=notice(p,t)+.51*look;
 double breath=.46+.54*pow(sin(2.26*t+.4*q),2);
 double syllable=.18+.57*pow(sin(10.41*t+q+.292*sin(7.6*t)),2)+.25*pow(sin(16.3*t+.46*q),2);
 part=.00463*exchange*syllable+.00153*look*breath+.00072*alert;
 smile+=.00112*exchange-.00047*alert;
 double blinkAt=p.id==20?41.67:p.id==21?42.281:p.id==28?19.66:-10.;
 open*=1.-.787*gaussian((t-blinkAt)/.059);
 double glanceClose=p.id==28?.78*gaussian((t-18.716)/.051):
 p.id==37?.82*gaussian((t-36.391)/.044):0.;
 open=min(1.025,open*(1+.044*alert))*(1-glanceClose);
 }
 double mouth(double z)const{
 double a=z/.025;
 return -.061-.00062*gaussian(z/.0032)+.00057*gaussian((abs(z)-.0064)/.0045)+(.0017+smile)*a*a+.0011*a*sin(q);
 }
 V relief(V p)const{
 double y=p.y,z=p.z,a=abs(z),e=a-.032;
 double nose=f.nose;
 // Columella, wing, nostril recess, nasolabial fold and mentolabial sulcus.
 double r=.0032*bump(z/.014,(y+.017)/.031)
 +nose*(.0056*bump((a-.0119)/.0052,(y+.034)/.0057)
 -.0049*bump((a-.0089)/.0039,(y+.0385)/.0026)
 +.0062*bump(z/.0039,(y+.039)/.0046))
 -.0016*bump((a-.0165+.49*(y+.04))/.0021,(y+.048)/.015)
 +.0013*bump((a-.004)/.0027,(y+.049)/.008)
 -.0028*bump(z/.017,(y+.073)/.0041)
 -.0014*bump((a-.026)/.004,(y+.059)/.006)
 +.0033*bump((a-.035)/.023,(y+.041)/.025)
 +.0038*bump(e/.021,(y+.006)/.014)
 -.0011*bump(e/.019,(y+.011+.002*cos(e*150))/.0019)
 -.0017*bump((a-.056)/.013,(y-.009)/.024);
 for(int i=0;i<3;i++){
 double w=y-.026-.0072*i+.0027*sin(62*z+.37*i+q)+.00074*cos(244*z+q);
 r-=age*.00051*bump(z/.043,w/.00087);
 r-=age*.00078*bump((a-.052)/.007,(y+.002+(a-.047)*(.07+i*.36))/.00092);
 }
 // Flatten the central dental arch slightly. Keep the temple continuous.
 r+=.0037*bump(z/.034,(y+.058)/.013);
 r+=.0021*alert*bump((a-.029)/.023,(y-.022)/.009);
 r-=.0012*alert*bump((a-.011)/.0041,(y-.017)/.01);
 r-=part*.32*bump(z/.032,(y+.078)/.014);
 r+=.0013*sin(q+61*z)*gaussian((y+.052)/.051);
 // Keep both eyes near one coronal plane. The bare cranium falls away
 // much more quickly here than the actual lateral orbital rim.
 r+=.0084*bump((a-.049)/.018,(y+.001)/.024)
 -.0023*bump((a-.024)/.013,(y-.003)/.008);
 r-=.0054*bump(z/.03,(y+.088)/.014);
 r+=.0057*bump((a-.043)/.019,(y+.067)/.022);
 r+=.0012*sin(z*148+q)*bump(z/.047,(y+.058)/.022);
 p.x+=r*smooth((p.x-.012)/.04);
 return p;
 }
 V at(double z,double y)const{return relief(f.point(z,y));}
};
template<class F>inline void filament(Mesh&m,int steps,double width,C c,F curve,V axis,int kind=22){
 int base=m.verts.size();
 for(int i=0;i<=steps;i++){
 double u=double(i)/steps;V p=curve(u),d=axis*(max(.000049,width*(1-.933*u)));
 m.point(p-d);m.point(p+d);
 int j=base+2*i;if(i)m.quad(j-2,j-1,j+1,j,c,kind);
 }
}
// Soft gathered crown, sewn leather peak and a narrow welt. The band
// shares the crown outline so that local creases do not open light leaks.
inline void cap(Mesh&m,C felt,double q){
 auto crown=[&](double a,double v){
 static constexpr Ring section28[]={
 {0,.102,.087},{.08,.104,.088},{.22,.105,.089},{.31,.109,.092},
 {.38,.116,.099},{.51,.117,.101},{.63,.113,.098},{.74,.103,.09},
 {.85,.086,.071},{.935,.054,.046},{.98,.025,.021},{1.,.008,.006}};
 auto k=section(section28,v);
 double bill=smooth((v-.22)/.2)*(1-smooth((v-.69)/.31));
 double folds=sin(10*a+.72*sin(4*a)+q+2*v)+.47*sin(21*a-4*v+q);
 double tuck=.0033*folds-.0023*pow(cos(3.*a),12)+.0018*sin(38*v+4*a);
 double rise=.067*v+.0037*cos(a+q)*sin(pi*v)+.004*v*sin(a)-.006;
 return V{(k.rx+bill*tuck)*cos(a)+.021*v-.005,rise+.0017*folds*bill,
 (k.rz+bill*tuck)*sin(a)+.006*v};
 };
 m.surface(80,34,felt,21,[&](double u,double v){return crown(tau*u,v);},true,true);
 for(double v:{.04,.201,.252})m.sweep(72,v==.252?.00133:.00059,tint(felt,v==.252?.54:1.14),21,[&](double u){
 double a=tau*u;return crown(a,v)+V{cos(a),0,sin(a)}*.0006;
 },5,Y);
 for(int j=0;j<6;j++)m.sweep(29,.00083,tint(felt,.814),21,[&](double u){
 double a=tau*(j+.5)/6+.018*sin(7*u+q);
 return crown(a,.258+.742*u)+V{cos(a),0,sin(a)}*.00067;
 },5,Y,.5);
 auto brim=[](double u,double v){
 double a=2*u-1,arc=1.027*a;
 double x=.096*cos(arc)+v*(.048-.041*a*a);
 return V{x,.001-.0069*v-.015*a*a+.0021*sin(3*a+v),.089*sin(arc)*(1+.076*v)};
 };
 m.surface(52,10,0x36271f,24,brim,false);
 m.sweep(57,.00192,0x30231c,24,[&](double u){return brim(u,1);},7,Y);
 m.sweep(52,.00049,0x7b6251,21,[&](double u){return brim(u,.893)+Y*.00061;},5,Y);
 for(int s:{-1,1})m.oval(crown(s*1.08,.147)+V{.0015,0,.002*s},{.0043,.0041,.003},0x865e38,12,12,7);
}
// Pullover work shirt, with the front split sewn down well above the waist.
// Braces, collar and placket are evaluated on the same animated shell.
inline void workshirt(Mesh&m,Person p,double t,double q){
 Pullover drape(t,q,p.id);
 C c=p.cloth;
 double breath=sin(1.49*t+q)+.29*sin(2.13*t+q);
 double strain=p.id==28?gestures::Action(28,t).heave:sin(1.72*t);
 auto shellBase=[&](double a,double h){
 static constexpr Ring cuts[]={
 {-.016,.127,.165},{.043,.136,.174},{.07,.146,.186},{.092,.151,.185},
 {.131,.146,.177},{.228,.132,.163},{.31,.137,.173},{.387,.141,.184},
 {.444,.138,.192},{.479,.124,.204},{.506,.109,.203},{.53,.092,.174},
 {.546,.081,.127},{.557,.073,.089},{.566,.068,.068}};
 auto ring=section(cuts,h);
 double x=cos(a),z=sin(a),side=abs(z);
 double shoulder=gaussian((h-.486)/.094),belt=gaussian((h-.115)/.081);
 double fall=.23+.77*side;
 double pull=.092*z*strain+.033*sin(3*a-.37)+.068*(x-.37)*(.7+z*.27);
 double flow=a+.048*sin(h*13+q)+.084*side*sin(h*4+strain);
 double f=.0029*sin(11*flow+.71*sin(4*flow))+.0029*sin(24*flow+3*h+q)
 +.0016*cos(37*a+7*h+1.3*sin(5*a+q))+.0024*sin(6*a-4.2*h);
 f+=belt*(.0061*cos(16*flow+1.13*sin(5*a))+.0058*sin(29*flow+4*h+q));
 for(int j=0;j<3;j++){
 double d=(h-.152-j*.119-pull-.049*side-.03*sin(4*a+j))/ (.014+j*.002);
 f+=(.0052+.0091*side)*(gaussian(d)-.58*gaussian(1.33*(d-1.28)))*fall;
 }
 f-=.006*shoulder*gaussian((side-.607)/.117);
 f*=smooth((h-.023)/.068)*smooth((.566-h)/.053);
 f+=.0043*breath*gaussian((h-.376)/.115);
 // Pull lines spread from the axillary seam into the lower placket.
 for(int s:{-1,1}){
 double rho=atan2(s*z,x);
 double fold=(h-.295-.096*rho-.027*s*strain)/.016;
 f+=.0073*gaussian((rho-.83)/.612)*(gaussian(fold)-.72*gaussian(fold-1.37));
 }
 return drape.offset(a,h)+V{(ring.rx+f)*x-.007*shoulder,h+.009*z*shoulder*sin(q)+.004*side*strain*shoulder,(ring.rz+f)*z};
 };
 fifty::Draped dx50(m,5,36,24,true,true,[&](double u,double v){return shellBase(tau*u,-.016+.582*v);});
#ifdef BAKE50
 return;
#endif
 auto shell=[&](double a,double h){return shellBase(a,h)+dx50(a/tau,(h+.016)/.582);};
 constexpr int n=114,rows=94;
 int shirtStart=m.faces.size();
 m.surface(n,rows,c,22,[&](double u,double v){return shell(tau*u,-.016+.582*v);},true,true);
 // Abrasion and sweat are fixed to the cloth, not to its world position.
 for(int i=0;i<n;i++)for(int j=0;j<rows;j++){
 double a=(i+.5)*tau/n,h=-.016+.582*(j+.5)/rows,x=cos(a),z=sin(a);
 double salt=bump((abs(z)-.974)/.092,(h-.39)/.089);
 double grime=gaussian((h-.076-.013*sin(5*a+q))/.049)+.78*gaussian((h-.542)/.051);
 double rub=gaussian((abs(z)-.58-.31*h)/.124)*smooth((x+.04)/.32);
 C shade=color(c,0x785c39,.219*salt+.177*grime+.104*rub);
 int k=shirtStart+2*(i+j*n);
 m.colors[k]=m.colors[k+1]=packed(shade);
 }
 auto offset=[&](double a,double h,double mm){return shell(a,h)+V{cos(a),0,sin(a)}*(mm*.001);};
 // Short button stand. Both turned edges cast their own fine shadow.
 auto panel=[&](double u,double v){
 double h=.278+.272*v;
 return offset((u-.5)*.175+.023*sin(5*v)+.032*strain*v,h,2.7+.63*cos(11*v));
 };
 m.surface(8,46,tint(c,1.036),22,panel,false);
 for(double u:{.044,.948}){
 m.sweep(39,.00094,tint(c,.814),22,[&](double v){return panel(u,v);},5,Z);
 for(int i=0;i<42;i++)
 m.rod(panel(u,(i+.16)/42)+X*.001,panel(u,(i+.81)/42)+X*.001,.00048,tint(c,1.14),22,4);
 }
 for(int j=0;j<4;j++){
 V b=panel(.482,.117+.247*j)+X*.0023;
 m.oval(b,{.0027,.0064,.0064},0x8a7152,4,16,7);
 m.oval(b+X*.0011,{.0017,.0047,.0047},0xb29772,4,14,5);
 for(int a:{-1,1})m.oval(b+V{.0027,a*.0017,0},{.0005,.00084,.00084},0x463628,22,7,4);
 m.rod(b+V{.0031,-.0021,0},b+V{.0031,.0021,0},.00058,tint(c,.88),22,4);
 }
 auto collar=[&](double u,double v){
 double a=.18+u*(tau-.36),s=sin(a),x=cos(a);
 return V{(.083-.006*v)*x-.002,.543+.033*v-.023*max(0.,x*x*x)+.004*sin(3*a),(.093-.016*v)*s};
 };
 m.surface(54,7,tint(c,1.05),22,collar,false);
 m.sweep(54,.0018,tint(c,.93),22,[&](double u){return collar(u,1);},6,Y);
 for(int s:{-1,1}){
 m.surface(12,16,tint(c,1.07),22,[&](double u,double v){
 double a=.106+.431*u;
 V top=collar(s>0?(a-.18)/(tau-.36):1-(a-.18)/(tau-.36),1);
 V b=offset(s*(.273+.086*u),.485+.046*u,5);
 return mix(top,b,v)+X*(.013*sin(pi*v));
 },false);
 // Stitched, darkened woven braces curve over the shoulder seam.
 C strap=0x58412d;
 auto brace=[&](double u,double v){
 double h=.053+.48*v;
 double a=s*(.526+.269*v+.039*sin(3*v)+(u-.5)*.208);
 return offset(a,h,5.3+1.7*sin(pi*u));
 };
 m.surface(8,62,strap,21,brace,false);
 for(double a:{.081,.919})m.sweep(52,.00117,0x87694a,22,[&](double v){return brace(a,v)+X*.00074;},5,Z);
 auto curve=[&](double u,double v){
 V a=brace(u,1),b=offset(s*(2.388-(u-.5)*.191),.514,6.);
 return mix(a,b,v)+Y*(.02*sin(pi*v))+Z*(s*.016*sin(pi*v));
 };
 m.surface(7,18,strap,21,curve,false);
 m.surface(8,36,strap,21,[&](double u,double v){
 double a=s*(2.388+.432*v-(u-.5)*.191);
 return offset(a,.514-.462*v,6);
 },false);
 for(double v:{.192,.235}){
 V b=V{.0033,0,.0028*s};
 m.rod(brace(0,v)+b,brace(1,v)+b,.0026,0x916837,12,8);
 }
 for(double u:{.013,.987}){
 V b=V{.0033,0,.0028*s};
 m.rod(brace(u,.192)+b,brace(u,.235)+b,.0024,0x906738,12,8);
 }
 m.oval(brace(.5,.024)+X*.003,{.005,.009,.009},0x644831,4,13,8);
 }
 m.loft({{.024,.146,.181},{.033,.149,.183},{.064,.149,.186},{.067,.147,.184}},leather,24,44);
}
inline constexpr bool continuousHead(int id){
 return id==28||id==29||id==20||id==21||id==31||id==32||id==16||id==19||id==37;
}
inline void portrait(Mesh&m,Person p,double t,C skin,C hair,bool woman){
 Head h(p,t,woman);double q=h.q;
 // Resolve the actual articulated rotation, including the extra throw
 // follow-through. A stand-alone head has no previous torso frame.
 double nod31=0.,yaw31=0.;
 auto &body=atlas.chest;
 if(atlas.id==p.id&&(body({.023,.699,0})-m.root.o).length()<.001){
 V e=m.root.i.unit();
 double x=e.dot(body.i.unit()),y=e.dot(body.j.unit()),z=e.dot(body.k.unit());
 nod31=atan2(y,hypot(x,z));yaw31=atan2(z,x);
 }
 atlas.id=-1;
 ::sculpt31::EyeLine eyes[2];
 for(int j=0;j<2;j++){
 double s=2*j-1;
 V origin=m.root({.091,.00028,s*.0316});
 double approach=.00047*tanh(4.3*sin(2.18*t+q)),raise=.00008;
 if(p.id==28){
 double down=gestures::cue(t,18.04,18.909,.236,.187)+gestures::cue(t,19.423,20.874,.187,.32);
 approach+=.00184*down-.0006*gestures::cue(t,19.034,19.373,.061,.116);
 raise-=.0028*down;
 }
 if(p.id==28&&(m.root.o-V{38.857,6.5,18.48}).length()<2.){
 V gaze=(yawlTarget(t)-origin).unit();
 double weight=gestures::cue(t,18.33,19.94,.391,.41);
 approach+=weight*clamp(gaze.dot(m.root.k)*.011,-.003,.003);
 raise+=weight*clamp(gaze.dot(m.root.j)*.011,-.0024,.0024);
 }
 if((p.id==20||p.id==21)&&abs(m.root.o.z+94.)<3.){
 V gaze=(pollTarget(t)-origin).unit();
 double w=notice(p,t+.089);
 approach+=w*clamp(gaze.dot(m.root.k)*.0119,-.0051,.0051);
 raise+=w*clamp(gaze.dot(m.root.j)*.0119,-.0031,.0031);
 }
 eyes[j]={approach,raise};
 }
 ::sculpt31::front(m,h,skin,hair,p.dress==LINEN&&p.id%3==1,nod31,yaw31,eyes);
 // Wavy locks rooted under the hat, with separate flyaways and tapered
 // side whiskers. All seeds depend on identity, never frame number.
 auto locks=[&](double a,double v){
 double l=.084+.054*gaussian((a-pi)/1.07)+.019*sin(7*a+q)+.004*cos(23*a);
 double y=.074-l*v;
 double angle=a+.088*sin(5*v+3*a+q);
 return h.f.contour(angle,y)+V{cos(angle),0,sin(angle)}*(.005+.009*sin(pi*v)+.0022*sin(32*a+6*v));
 };
 m.surface(72,15,hair,22,[&](double u,double v){return locks(.874+u*(tau-1.748),v);},false);
 for(int i=0;i<966;i++){
 double a=.87+(tau-1.74)*(i+rand01(i+57))/966.;
 double r=rand01(i+p.id*53),w=rand01(i+47);
 filament(m,10,.00015+.00046*w,tint(hair,.66+.83*r),[&](double v){
 double u=.083+v*(.83+.184*r);
 return locks(a+.014*sin(6*u+11*w),u)+V{cos(a),.16,sin(a)}*(.0012+.0036*r+.0013*sin(12*u+w*6));
 },V{-sin(a),0,cos(a)});
 }
 if(!woman)for(int s:{-1,1}){
 for(int j=0;j<142;j++){
 double r=rand01(j+31),w=rand01(j+56),v=rand01(j+721);
 double a=1.136+.267*r-.133*v,y=.027-.064*v;
 filament(m,5,.00012+.00035*w,tint(hair,.81+.57*v),[&](double u){
 double b=a-.075*u+.033*sin(u*6+r*7);
 return h.relief(h.f.contour(s*b,y-u*(.013+.013*r)))+V{cos(b),0,s*sin(b)}*(.001+.004*w+.0012*sin(pi*u));
 },X);
 }
 // Short, discontinuous whiskers break up the lower cheek and chin.
 for(int j=0;j<829;j++){
 double z=.045*rand01(j+17+33*s),y=-.064-.027*rand01(j+97-29*s);
 y+=.028*smooth((z-.025)/.022)*rand01(j+19);
 double w=.00063+.00172*rand01(j+68);
 filament(m,1,.000094,tint(hair,.73+rand01(52+j)),[&](double u){
 return ::sculpt31::follicle(h,z*s,y,nod31,yaw31)+X*(-.00009+.00114*u)+V{0,-w*u,s*.00067*u};
 },Z);
 }
 if(p.id%4==0)for(int j=0;j<196;j++){
 double r=rand01(169+j+41*s),v=rand01(42+j-7*s),w=rand01(411+j+32*s);
 filament(m,5,.000165+.000177*v,tint(hair,.62+.84*r),[&](double u){
 double z=.00027+.021*r+u*(.002+.007*v)+.00067*sin(7*u+5*w);
 return h.at(s*z,-.046-.007*r-.004*w-(.005+.006*r+.003*w)*u)+X*(.00037+.0016*v+.0023*sin(pi*u));
 },Z);
 }
 }
}
}
