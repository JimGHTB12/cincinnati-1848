#pragma once
// The line is constrained in two places by the cleat and the worker's
// hands. Transfer load through a footstep and lumbar bend while keeping the
// solver's measured grips exactly fixed in world space.
namespace counterpose {
struct Load {
 double step,over,follow,heel,recoil=0.;
 V pelvis;
 explicit Load(int id,double t){
  if(id!=28){step=over=follow=heel=0.;return;}
  step=gestures::cue(t,19.047,21.754,.487,.593);
  over=gestures::cue(t,19.211,21.543,.634,.886);
  follow=gestures::cue(t,19.439,20.486,.526,.309);
  heel=gestures::cue(t,19.457,20.781,.387,.625);
  double ready=gestures::cue(t,18.733,19.518,.299,.46);
  pelvis=V{.079*over-.025*ready+.016*follow,
           -.035*ready-.018*sin(pi*step)-.025*follow,
           .054*ready-.113*over-.023*follow};
  // Brace under the arrested line. The hands remain the unchanged
  // endpoints of the solved rope, the pelvis accepts the impulse.
  double age=max(0.,t-20.682);
  recoil=sin(11.73*age)*exp(-4.2*age)*smooth(age/.087);
  pelvis=pelvis+V{.069,-.073,-.047}*recoil;
 }
 void place(V&foot,double& bend,int side)const{
  if(side<0){
   foot.x+=.283*step;
   foot.y+=.078*sin(pi*step);
   foot.z+=.024*step;
   bend-=.134*sin(tau*step);
  }else{
   // Rotate the unweighted shoe about the planted toe, without sliding
   // either the forepart of the sole or the toe down through the deck.
   double a=-.347*heel;
   V pin={.197,-.076,0};
   foot=foot+(pin-pitch(a)(pin));
   bend+=a;
  }
 }
 void spine(Mesh&m,int first,V offset)const{
  if(!(step||over||heel||pelvis.length()>0.))return;
  for(int i=first;i<int(m.verts.size());i++){
   V q=m.verts[i];
   double y=(q-m.root.o).dot(m.root.j)/m.root.j.dot(m.root.j);
   V follow=m.root.vec({.046,-.034,-.036})*(recoil*smooth((y-.19)/.354));
   m.verts[i]=q+offset*(1.-smooth((y-.053)/.411))+follow;
  }
 }
};
// Samples from the released line's low point, with a delayed gaze cue.
// The eyes leave the skiff first and follow an arcing, then sinking bight.
inline void pursue(const Mesh&m,double t,double turn,double&glance,double&nod){
 double k=gestures::cue(t,19.562,21.908,.358,.697);
 if(k==0)return;
 struct Knot{double time;V p;};
 constexpr Knot track[]={
  {19.54,{38.56370,5.27607,19.50257}},
  {19.78,{39.15223,5.26348,19.87885}},
  {20.1,{39.77555,4.34255,20.15581}},
  {20.4,{40.35323,2.61468,20.40055}},
  {20.713,{40.86993,-0.03562,20.63680}},
  {21.0,{41.01525,0.01444,19.99047}},
  {21.5,{40.13020,-0.00459,19.77821}},
  {22.0,{39.31690,-0.00920,19.62751}}};
 double at=t-.074;
 int i=0;while(i<6&&track[i+1].time<at)i++;
 Knot a=track[i],b=track[i+1];
 V p=mix(a.p,b.p,sat((at-a.time)/(b.time-a.time)));
 V d=p-m.root({.023,.699,0});
 double x=d.dot(m.root.i),y=d.dot(m.root.j),z=d.dot(m.root.k);
 double target=clamp(atan2(z,x),-.86,.86)+.51*turn;
 double tilt=clamp(atan2(y,hypot(x,z)),-.713,.192);
 glance+=k*(target-glance);
 nod+=k*(tilt-nod);
}
}
