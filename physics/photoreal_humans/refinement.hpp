#pragma once
#include "human.hpp"
namespace human49 {
// Optional revision over the frozen first release. Apply once in millimetres
// before personLocal. All masks are evaluated in the unposed subject frame.
namespace refine {
inline V expression(V p,float blink){
 float x=fabsf(p.x),y=p.y,z=p.z;
 float side=p.x>0?1:-1;
 float mouth=bell((y-661)/6)*smooth(29,18,x)*smooth(133,148,z);
 float cupid=.62f*bell((x-6)/4)-.36f*bell(x/3)-.68f*bell((x-15)/5);
 p.y+=mouth*(cupid+.039f*p.x+.13f*sinf(.5f*p.x));
 p.z-=1.55f*bell((y-645)/3.2f)*bell(x/16)*smooth(136,146,z);
 p.z+=mouth*(.82f*bell((y-655)/3)-.45f*bell((y-661)/2));
 float eye=bell((x-31)/17)*smooth(124,136,z);
 float outer=bell((x-43)/6)*bell((y-728)/3.5f)*smooth(122,132,z);
 float inner=bell((x-19)/4)*bell((y-727)/2.2f)*smooth(126,136,z);
 float upper=eye*bell((y-733)/2.6f);
 float lower=eye*bell((y-724)/2.f);
 p.y+=(lower*(-.11f-.09f*side)+upper*(.31f-.16f*side))*(1-blink);
 p.z+=.27f*lower-.36f*upper+.63f*inner-.69f*outer;
 p.x+=side*(-.62f*outer+.64f*inner);
 return p;
}
inline V nudge(V p,const Person& who){
 V q=expression(p,who.blink);
 float x=fabsf(p.x);
 // Soften the closed base-mesh fold at the nostril and nasal wing.
 float cheek=bell((p.y-690)/8)*bell((x-17)/3)*smooth(131,151,p.z);
 q.z+=.54f*cheek;
 // Ease the profile through the philtrum and below the lower lip.
 float nasal=bell(x/12)*bell((p.y-693)/13)*smooth(148,166,p.z);
 float chin=bell(x/24)*bell((p.y-632)/13)*smooth(122,145,p.z);
 q.z-=1.59f*nasal+1.15f*chin;
 q.z+=.81f*bell((p.y-661)/10)*bell(x/17)*smooth(132,147,p.z);
 q.z+=.27f*bell((p.y-672)/9)*bell((x-4)/2)*smooth(138,148,p.z);
 return q;
}
inline void reviseCurves(Model& m,const Person& who){
 unsigned ids[4]={};
 for(unsigned j=0;j<m.segment.size();){
  auto s=m.segment[j];unsigned k=j+1;
  while(k<m.segment.size()&&m.segment[k].id==s.id)k++;
  unsigned steps=k-j;
  auto p=m.control.data()+s.start;V root=p[0];
  unsigned serial=ids[s.kind]++;
  Rand rng{who.seed+hash49((unsigned(s.kind)<<28)|serial)};
  float side=root.x>0?1:-1;
  float x=fabsf(root.x);
  float a=rng.sym(),b=rng.sym(),c=rng.sym();
  float phase=sinf(root.x*.244f+.105f*root.y+.205f*root.z);
  float patch=.46f*sinf(.39f*root.z+.16f*root.x)+.54f*cosf(.38f*root.y-.24f*root.x);
  // Classify by the anatomical margin, including at full closure.
  // A posed-Y test flips direction during a blink.
  float cluster=roundf((x+.16f*side)*.71f)/.71f-.16f*side;
  bool upper=(serial%90u)>=30u;
  float lens=.67f+.28f*sinf(3.15f*cluster)+.29f*a;
  for(unsigned i=0;i<steps+3;i++){
   float t=sat((float(i)-1)/steps);
   V delta=p[i]-root;
   if(s.kind==Lash){
    V origin=expression(root,who.blink);
    V d=delta*((upper?.51f:.53f)+.62f*lens);
    d.x+=side*t*((cluster-x)*1.22f+.23f*b+.59f*sinf(3.15f*cluster));
    if(upper)d.y-=.64f*sinf(pi*t)+who.blink*t*3.6f;
    d.y+=t*(upper?1:-1)*(.53f*c+.22f*sinf(2.5f*cluster));
    d.z+=t*t*b*.59f;
    p[i]=origin+d+V{0,0,-.063f};
    m.radius[s.start+i]*=(upper?1.05f:.87f)+.11f*c;
   }else if(s.kind==Beard){
    float lip=bell((root.y-673)/5)*smooth(28,17,x);
    float burn=smooth(47,65,x)*smooth(114,80,root.z);
    float tail=smooth(698,664,root.y);
    float envelope=smooth(27,11,fabsf(root.z-83-9*tail));
    float variation=.51f+.39f*patch+.26f*a;
    float factor=.33f+sat(variation)*.71f;
    factor+=lip*.43f+burn*(.49f*envelope+.15f*c-.28f*tail);
    float edge=smooth(698,676,root.y)*smooth(104,79,root.z);
    float border=17.f-9.f*edge+2.8f*phase+1.6f*a;
    float feather=smooth(border+5,border-3,fabsf(root.z-85-4*edge));
    float taper=1-burn*(1-feather*(.18f+.82f*smooth(661,696,root.y+4*phase)));
    factor*=taper;
    p[i]=nudge(root,who)+delta*fmaxf(.009f,factor)
      +V{side*.6f*b,.74f*a,1.3f*phase}*(burn*t*t*taper);
   }else if(s.kind==Scalp){
    float edge=smooth(99,131,root.z)*smooth(804,784,root.y);
    float lift=1.27f*phase+1.65f*patch+.49f*c;
    p[i]+=V{side*.52f*lift,lift,1.42f*patch}*(t*sinf(2.4f*t));
    p[i]=mix(p[i],root,edge*.39f*sat(.32f+.67f*b+.41f*phase));
   }else if(s.kind==Brow){
    float arch=smooth(32,14,x);
    p[i]=root+delta*(.83f+.32f*a)+V{side*(.43f*b-2.3f*arch),1.43f*phase+.81f*c+arch*1.93f,.51f*c}*t;
   }
  }
  // Extrapolate endpoint controls to eliminate the clamped uniform
  // spline's one-sixth-segment lift away from the emitting triangle.
  p[0]=p[1]*2-p[2];
  j=k;
 }

}
constexpr unsigned eyeStride=1+109*112+1+1+28*112+85*12;
// The rig caches groom curves and cage faces separately. Call after adding
// the eye vertices, before unit conversion, once per shutter endpoint.
// Actor recomputation of the skin normals remains unchanged.
inline void pose(Model& m,unsigned skinCount,const Person& who){
 if(m.vertex.size()!=skinCount+2*eyeStride)
  throw std::invalid_argument("Need the full anatomical eye rings");
 for(unsigned i=0;i<skinCount;i++)m.vertex[i].p=nudge(m.vertex[i].p,who);
 for(unsigned side=0;side<2;side++){
  unsigned base=skinCount+side*eyeStride;
  float squeeze=smooth(.15f,.94f,who.blink);
  float shift=1.06f-1.56f*squeeze;
  for(unsigned j=0;j<eyeStride-85*12;j++)m.vertex[base+j].p.z+=shift;
  for(unsigned j=0;j<85*12;j++){
   auto& v=m.vertex[base+eyeStride-85*12+j];
   float u=float(j/12)/84.f;
   float t=.07f+.055f*sinf(u*19+.38f*side)+.036f*cosf(42*u);
   v.p=nudge(v.p,who)+V{0,.035f,-t};
  }
 }
 reviseCurves(m,who);
}
inline void head(Model& m,const Person& who){
 unsigned skinCount=unsigned(m.vertex.size())-2*eyeStride;
 pose(m,skinCount,who);
 for(unsigned i=0;i<skinCount;i++)m.vertex[i].n={};
 for(unsigned i=0;i<m.tri.size();i++)if(m.mat[i]==Skin){
  auto q=m.tri[i];auto& a=m.vertex[q.a];auto& b=m.vertex[q.b];auto& c=m.vertex[q.c];
  V n=cross(b.p-a.p,c.p-a.p);
  a.n+=n;b.n+=n;c.n+=n;
 }
 for(unsigned i=0;i<skinCount;i++)m.vertex[i].n=unit(m.vertex[i].n);
}
}
inline Model refined(const Person& who){
 auto m=build(who);if(who.part==Head)refine::head(m,who);
 return m;
}
}
