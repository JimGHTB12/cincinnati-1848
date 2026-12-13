#pragma once
#include "mesh.hpp"
// One coherent response to the Kentucky forefoot movement. Shoulder and
// cheek motion anticipate the hoof. The man takes a small loop of leather
// in his near hand then pays it back as the horse squares up.
namespace carter {
// Last dry contact belongs to the bed, not the earlier water crossing.
constexpr double surface=55.283984086,plant=55.67;
struct Motion {
 double bear=0,ease=0,catchLine=0,follow=0,nod=0;
 double load=0,take=0,spill=0,recover=0,impact=0,check=0;
 Motion(bool active,double t){
  if(!active)return;
  load=gestures::cue(t,54.373,55.922,.489,.53);
  check=gestures::cue(t,54.661,56.968,.753,.873);
  take=gestures::cue(t,54.927,56.463,.431,.927);
  spill=gestures::cue(t,55.531,57.399,.629,.894);
  recover=gestures::cue(t,56.755,58.44,.648,.83);
  bear=gestures::cue(t,plant-.158,plant+.526,.254,.43);
  ease=gestures::cue(t,plant-.257,plant+.236,.232,.261);
  catchLine=gestures::cue(t,plant-.052,plant+.517,.197,.372);
  follow=gestures::cue(t,plant-.181,plant+.528,.312,.397);
  nod=gestures::cue(t,plant-.112,plant+.612,.309,.415);
  double f=t-surface;
  impact=f<=0?0.:12.7*f*exp(-5.62*f)*cos(9.73*f);
 }
 void answer(double&lean,double&cant,double&turn)const{
  lean+=.218*take-.121*spill+.123*impact-.124*follow;
  cant+=.126*check-.084*spill+.052*follow;
  turn-=.194*take-.1*spill;
 }
 void guide(V&w,V&shoulder,int side)const{
  // Hands pay forward as the muzzle descends, then the nearer elbow
  // takes up the bight. The other hand follows a smaller arc.
  double share=side>0?1.:.47;
  w=w+(V{.068,-.062,.014*side}*ease+V{-.087,.053,.018*side}*catchLine)*share;
  shoulder=shoulder+(V{.022,-.034,.008*side}*ease+V{-.019,.012,0}*catchLine)*share;
  if(side>0){
   w=w+V{-.201,.176,.084}*take+V{.058,.047,-.036}*spill+V{.079,-.085,.024}*impact;
   shoulder=shoulder+V{-.057,.031,.009}*take;
  }else{
   w=w+V{.023,.052,.042}*check+V{-.091,.079,.026}*spill;
   shoulder=shoulder+V{.025,-.012,-.016}*take;
  }
 }
 V barrel(double paw)const{
  return {-.046*load+.065*spill-.019*recover,
          .039*load-.023*spill-.031*impact-.012*bear,-.054*load+.033*spill-.019*paw};
 }
};
}
