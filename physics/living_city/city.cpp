#include "contact.hpp"
#include "freight.hpp"
#include "horse.hpp"
#include "quay.hpp"
void live(Mesh&,double,const double*,int);
#include "batch.hpp"
extern "C" Mesh* build(double t,const double* data,int group,size_t *counts,void** buffers){
 Mesh*m=new Mesh;
 bool parallel=group==0&&!restPass&&batch::parallelism()>1;
 if(parallel)batch::evaluate(*m,t,data,batch::parallelism());
 else if(group==-1){freight(*m);quay::apron(*m);}else {
  live(*m,t,data,group);
  // Reserve generic cloth 10 for weathered static cargo on the landing.
  for(auto& k:m->kinds)if(k==10)k=22;
 }
 if(!parallel)m->finish();
 counts[0]=m->verts.size();counts[1]=m->faces.size();
 buffers[0]=m->verts.data();buffers[1]=m->faces.data();buffers[2]=m->colors.data();
 buffers[3]=m->kinds.data();buffers[4]=m->normals.data();
 return m;
}
extern "C" void release(Mesh*m){delete m;}
extern "C" void set_bind(bool bind){restPass=bind;}
extern "C" void rest_uv(const Mesh*m,float*uv){m->unwrap(uv);}
#include "staging.hpp"

extern "C" void street_map(const int8_t* map){support::street=map;}
extern "C" void contact_map(const int8_t* map){support::grid=map;}
// Same pose and grade code as the rendered carriage. Eight soles and four
// wheel bottoms. Final column is clearance over the sampled support.
extern "C" void debug_tracks(double t,double d,double reference,double* out){
 double x=-40+d-reference,f=smooth((4.-t)/1.6)+smooth((t-10.)/1.6);
 auto emit=[&](double x,double y,double z,double offset){*out++=x;*out++=y;*out++=z;*out++=offset;};
 for(int team=0;team<=1;team++){
  Path leg=horsePath(t,d,f,team,-.065);
  for(V a:leg.hoof){
   double z=-108+(team-.5)*1.12+a.z,offset=a.y+.065*a.z;
   emit(x+a.x,support::patch(x+a.x,z)+offset,z,offset);
  }
 }
 for(int j:{0,1})for(int s:{-1,1}){
  double xx=x-(j?3.976:2.14),r=j?.696:.496,z=-108+.8*s;
  double bottom=support::hub(xx,z,r)-r;
  emit(xx,bottom,z,bottom-support::patch(xx,z,.024));
 }
}

extern "C" void debug_ride(double t,double* out){
 double x=-40+ride::distance(t)-ride::distance(42);
 double y=ground(-108)+.011;
 auto q=ride::solve(t,x,y);
 for(int j:{0,1})for(int s:{0,1}){
  *out++=q.hub[j][s]-ride::radius[j];
 }
 for(double v:{x,q.heave,q.rock,q.bank,q.seat,q.brace,q.roll})*out++=v;
}

// Same integration instance as the visible cast, exposed to the water team.
extern "C" void cast_nodes(double t,double* out){
 auto x=messenger::positions(messenger::handsAt(t),t);
 memcpy(out,x.data(),x.size()*sizeof(V));
}

#include "../xpbd_cloth_equine/curves50.inl"

// Caller owns double[42][36][3]. The same arm and gaze path serves
// the geometric renderer, collision checks and moving hair guides.
extern "C" void actor_sockets(double t,const double* data,V* out){
 Mesh frame;
 socket08::buffer=out;
 for(int group:{1,2,3,4,5,6,8})live(frame,t,data,group);
 socket08::buffer=nullptr;
}

#include "../uncanny_life/curves28.inl"
