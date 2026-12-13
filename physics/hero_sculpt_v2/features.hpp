#pragma once
// All measurements are in the local eye-line frame (+X forward, +Y up).
// The aperture coordinate is a material coordinate, independent of gaze.
namespace sculpt31 {
struct EyeLine {
 double lateral=0,height=0;
};
struct Eyelid {
 double s,z,y,a,w,lo,hi;
 template<class H>
 Eyelid(const H& h,double reference){
  s=reference>=0?1.:-1.;
  z=s*(.0316+.00057*s*sin(h.q)+.00044*cos(h.q*.7));
  y=.00028+s*.00063*cos(h.q);
  a=(reference-z)*s/.01462;
  w=pow(max(.0016,1-a*a),.67);
  double slope=y+.00129*a-.00066*a*a+.00026*sin(3.6*a+h.q);
  double lift=(.018+.982*h.open)*w;
  lo=slope-.00364*w+.00062*h.alert*w-.00033*w*a;
  hi=lo+(.00874-.00134*a-.00083*a*a+.00039*s*cos(h.q))*lift;
 }
 double height(double j)const{
  // A continuous rectangular lattice whose central rows follow both
  // eyelid margins. Keep the upper lid moving over a stable corneal apex.
  double neutral=-.018+.036*j/74.;
  double v=j<23?(j/23.):j<=51?(j-23)/28.:(j-51)/23.;
  double grid=j<23?-.018+(.018+lo)*v*(1.58-.58*v)
             :j<=51?lo+(hi-lo)*v:hi+(.018-hi)*v*(.42+.58*v);
  return neutral+(grid-neutral)*smooth((1.38-abs(a))/.36);
 }
};
template<class H>inline V cornea(const H& h,const Eyelid& e,V p,EyeLine gaze){
 if(abs(e.a)>1.46||abs(p.y)>.023||p.x<.031)return p;
 double d=max(e.lo-p.y,p.y-e.hi);
 double arc=(p.y-e.y)/.008;
 double top=p.y>.5*(e.hi+e.lo);
 double fall=top?.00885:.0109;
 double outer=max(0.,abs(e.a)-.976)*.0146;
 double edge=hypot(max(d,0.),outer);
 double lens=hypot(p.z-e.z-gaze.lateral,p.y-e.y-gaze.height);
 double bulb=.09289+.00073*e.s*cos(h.q)-.00352*e.a-.00641*e.a*e.a-.00183*arc*arc;
 double apex=.00121*ridge(lens/.00513);
 double rim=(top?.00153:.00096)*ridge((d-.0013)/.00179)
           +.00043*ridge((d-.00018)/.00034);
 double fold=top?-.00074*ridge((d-.0053+.0012*e.a)/.00057)
                :-.00059*ridge((d-.0041-.00061*sin(4*e.a))/.0008);
 double blend=(1.-smooth(edge/fall))*smooth((1.405-abs(e.a))/.386);
 double x=bulb+apex+rim+fold*e.w;
 p.x+=(x-p.x)*blend;
 return p;
}
template<class H>
inline V opticTone(const H& h,Eyelid e,EyeLine gaze,V p,V base,bool& wet){
 if(abs(e.a)>1.42||abs(p.y)>.021||p.x<.038)return base;
 double d=max(e.lo-p.y,p.y-e.hi);
 double canthus=max(abs(e.a)-1.,0.)*.015;
 double inside=(1.-smooth((d+.000029)/.000125))*(1.-smooth(canthus/.00054));
 double lower=p.y<e.lo;
 double line=e.w*ridge((d-.00048)/.00045);
 double lacrimal=spot((e.a+.93)/.091,(p.y-e.y+.001)/.00163);
 base=base*(1.-.17*e.w*ridge((d-.005+.001*e.a)/.00068));
 base=mix(base,V{146,68,57},.43*line+.43*lacrimal);
 if(d>0&&!lower)base=base*(1-.48*line);
 if(inside<.001)return base;
 wet=inside>.85;
 double x=p.z-e.z-gaze.lateral+.00027*e.s,y=p.y-e.y-gaze.height;
 double r=hypot(x,y),angle=atan2(y,x);
 double iris=.00586+.00014*cos(h.q),pupil=.00209+.00026*sin(h.q)+.00023*h.alert;
 double vessel=0.;
 for(int j=0;j<4;j++){
  double branch=y-.00191*(j-1.62)+.00021*sin(1135*x+j+h.q)+.00038*cos(430*x-j);
  vessel+=ridge(branch/.00013)*smooth((abs(x)-.006)/.006);
 }
 double tint=.85+.136*e.w-.121*ridge((p.y-e.hi)/.0018);
 V sclera=V{194,178,163}*tint+V{13,-18,-19}*vessel;
 sclera=mix(sclera,V{169,95,85},.76*lacrimal+.36*ridge((e.a-.995)/.24));
 double fibril=.76+.131*sin(37*angle+.47*cos(823*r))+.072*cos(angle*57+515*r)
           +.11*ridge((r-.0039+.00023*cos(17*angle))/.00042)+.09*sin(angle*23-r*681);
 V pigment=mix(V{91,61,36},V{78,79,51},.5+.45*sin(4.3*h.q))*fibril;
 pigment=mix(pigment,V{26,20,16},smooth((r-iris+.00095)/.00069));
 pigment=mix(V{9,7,6},pigment,smooth((r-pupil+.00014)/.00024));
 V c=mix(pigment,sclera,smooth((r-iris+.0001)/.00034));
 return mix(base,c,inside);
}
// A shallow mouth aperture follows the same facial mesh through lip motion.
// Dark pigment ends at the alar rim, with no coplanar nostril plates.
template<class H>inline V expression(const H& h,V p){
 if(p.x<.006)return p;
 double y=p.y,z=p.z,a=abs(z);
 double side=z>0?1.:-1.,gate=smooth((p.x-.012)/.037);
 double n=(a-.00973)/.00405,t=(y+.0383-.00117*n-.00032*side)/.00193;
 double nose=hypot(n,t);
 double w=1-smooth((a-.0156)/.0112);
 double d=y-h.mouth(z),slit=.00029+.5*h.part;
 double top=.0052+.00128*ridge((a-.006)/.0045)-.00062*ridge(a/.0023);
 double lip=(abs(d)-slit)/((d>0?top:.00652)*(.28+.72*w));
 double bow=.00296*ridge((lip-.36)/.62)+.00037*ridge((lip-.91)/.114);
 double cheek=.00762*spot((a-.044)/.023,(y+.021)/.015)+.0037*spot((a-.051)/.018,(y+.005)/.028);
 double chin=.00436*spot(z/.022,(y+.087)/.01)-.00315*spot(z/.015,(y+.073)/.004);
 double crease=.00084*ridge((a-.017+(y+.041)*.64)/.0031)*ridge((y+.053)/.012);
 double surface=.00032*sin(148*z+49*y+h.q)*sin(78*y+h.q);
 double notch=.0039*ridge(nose/.74)-.00092*ridge((nose-1.24)/.27);
 p.x+=gate*(w*(bow-.00146*ridge(d/(slit+.00031)))+chin-cheek-crease-notch+surface);
 return p;
}
template<class H>inline V complexion(const H& h,V p,V dye){
 if(p.x<.026)return dye;
 double y=p.y,z=p.z,a=abs(z),side=z>0?1.:-1.;
 double n=(a-.00973)/.00405,t=(y+.0383-.00117*n-.00032*side)/.00193;
 double r=hypot(n,t);
 double nares=1.-smooth((r-.54)/.59);
 dye=mix(dye,V{34,16,12},nares);
 dye=dye*(1.+.077*ridge((r-1.24)/.23));
 double w=1.-smooth((a-.0156)/.0112);
 double d=y-h.mouth(z),slit=.00029+.5*h.part;
 double ht=(d>0?.0052+.00128*ridge((a-.006)/.0045)-.00062*ridge(a/.0023):.00652)*(.28+.72*w);
 double line=abs(d)-slit;
 double crease=.039*sin(z*2411+2.3*d/.003+.7*sin(537*z))+.029*sin(z*1153-2*d/.004);
 V lip=mix(dye,V{152,71,62},.49)*(1.+crease+(d>0?-.089:.049));
 lip=mix(V{46,20,16},lip,smooth((line+.00038)/.0012));
 dye=mix(dye,lip,(1-smooth((line/ht-.69)/.45))*sqrt(w));
 return dye;
}
}
