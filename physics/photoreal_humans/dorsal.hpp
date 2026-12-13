#pragma once
#include "human.hpp"
namespace human49 {
// hm31 wrist frame, mm. The curve stream is sampled entirely in the rest
// pose, then pushed through each triangle's deformation gradient. No closest
// point reassignment or random reseeding per shutter sample.
namespace dorsal {
struct Digit {V base,pip,dip,tip,arch;};
constexpr Digit bones[]={
 {{19.294f,32.863f,-17.521f},{40.381f,49.817f,-31.183f},{63.405f,79.449f,-47.473f},{73.494f,105.181f,-63.629f},{.948f,-.237f,.215f}},
 {{26.946f,107.379f,-12.032f},{30.979f,136.807f,-19.225f},{33.072f,160.953f,-29.815f},{35.353f,185.267f,-44.485f},{.19f,.494f,.848f}},
 {{0,106.71f,-7},{-5.05f,141.942f,-18.436f},{-7.576f,169.971f,-29.518f},{-10.775f,196.014f,-43.092f},{.027f,.465f,.885f}},
 {{-20.279f,100.162f,-6.737f},{-30.488f,131.232f,-15.956f},{-36.187f,154.153f,-24.082f},{-44.453f,178.317f,-36.368f},{-.028f,.446f,.895f}},
 {{-39.708f,90.309f,-12.032f},{-49.449f,111.099f,-19.5f},{-55.406f,125.408f,-25.837f},{-63.315f,142.683f,-34.67f},{-.148f,.396f,.906f}}
};
inline float density(V p,V n,V& guide){
 float w=smooth(-1,10,p.y)*smooth(111,83,p.y)*smooth(-9,1,p.z)*smooth(.29f,.8f,n.z);
 guide=unit({.17f+.13f*sinf(p.x*.2f),-1,.04f});
 for(int digit=0;digit<5;digit++){
  auto& b=bones[digit];
  V a=digit?b.base:b.pip;
  V v=(digit?b.pip:b.dip)-a;
  float t=dot(p-a,v)/dot(v,v);
  if(t<-.44f||t>1.08f||len(p-a-v*t)>14)continue;
  float amount=smooth(-.44f,-.06f,t)*smooth(1.08f,.74f,t)*smooth(.09f,.72f,dot(n,b.arch));
  if(amount*2>w){guide=unit(-v);w=amount*2;}
 }
 return w*(.65f+.24f*sinf(.51f*p.x+.37f*p.y)+.11f*cosf(.24f*p.y));
}
inline void grow(Model& m,unsigned seed=1848037,unsigned count=1090){
 struct Site {unsigned id;V guide;float cdf;};
 std::vector<Site> sites;float total=0;
 for(unsigned i=0;i<m.tri.size();i++){
  if(m.mat[i]!=Skin)continue;
  auto q=m.tri[i];auto a=m.vertex[q.a].rest,b=m.vertex[q.b].rest,c=m.vertex[q.c].rest;
  V area=cross(c-a,b-a),guide;
  float w=density((a+b+c)/3,unit(area),guide)*len(area);
  if(w>0){total+=w;sites.push_back({i,guide,total});}
 }
 if(sites.empty())throw std::runtime_error("Missing dorsal sites");
 Rand rng{seed};
 for(unsigned i=0;i<count;i++){
  auto& site=*std::lower_bound(sites.begin(),sites.end(),rng()*total,
    [](const Site& a,float t){return a.cdf<t;});
  auto q=m.tri[site.id];auto a=m.vertex[q.a],b=m.vertex[q.b],c=m.vertex[q.c];
  float u=sqrtf(rng()),v=rng();
  V p=mix(a.p,mix(b.p,c.p,v),u),n=unit(mix(a.n,mix(b.n,c.n,v),u));
  // In both triangles Y points towards the third vertex. The mesh is
  // mirrored between rest and pose, so using the outward normal of the
  // rest cage here would mirror every comb direction across edge AB.
  V x=unit(b.rest-a.rest),y=unit(cross(cross(x,c.rest-a.rest),x));
  V X=unit(b.p-a.p),Y=unit(cross(cross(X,c.p-a.p),X));
  V d=X*dot(x,site.guide)+Y*dot(y,site.guide);
  d=unit(d-n*dot(n,d));V w=cross(n,d);
  // Short, fine vellus hairs lie close to the back of the hand.
  // Vary local lay to avoid a parallel comb of bright shafts.
  float tilt=.17f+.27f*rng(),spread=.79f*rng.sym(),curve=.46f*rng.sym();
  float length=(.67f+1.38f*rng())*(rng()<.075f?1.48f:1);
  m.strand(Beard,4,.010f+.009f*rng(),[&](float t){
   return p-n*.040f+length*t*(d*.84f+w*(spread+t*curve)+n*(tilt-.13f*t));
  });
  // Uniform B-splines begin at (P0 + 4P1 + P2)/6. Extrapolating the
  // first control makes the first evaluated point coincide with P1.
  unsigned k=m.segment[m.segment.size()-4].start;
  m.control[k]=m.control[k+1]*2-m.control[k+2];
 }
}
}
}
