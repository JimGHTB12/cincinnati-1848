// Independent of the viewing eye. This is the real curved front surface of
// the box camera and its hand-fitted brass mount, facing the Kentucky shore.
RT_DEVICE V barrelAxis(){return V(-.452004f,.892016f,0);}
RT_DEVICE V barrelSite(){return V(291.1,-510.6,20);}
RT_DEVICE bool opticalFront(Hit h,V p){
 if(h.k!=GLASS||fabsf(p.x-291.1f)>.08f||fabsf(p.y+510.6f)>.08f)return false;
 V q=p-barrelSite(),axis=barrelAxis();float z=dot(q,axis);
 return z>.018f&&z<.033f&&len(q-axis*z)<.0422f;
}
RT_DEVICE V uncoated(V n,V d){
 // Uncoated crown glass. Per-band reflection includes both polarisations.
 float u=sat(-dot(n,d));
 V k=V(1.5135f,1.5183f,1.5241f);
 auto r=[&](float eta){
  float c=sqrtf(1-(1-u*u)/(eta*eta));
  return .5f*(sq((u-eta*c)/(u+eta*c))+sq((c-eta*u)/(c+eta*u)));
 };
 return V(r(k.x),r(k.y),r(k.z));
}
RT_DEVICE bool brassCamera(V p,V g,U kind,V &n,V &albedo,V &f0,float &rough,float &metal,V base,float fp){
 if(fabsf(p.y+510.6f)>.85f||fabsf(p.x-291.1f)>.8f||fabsf(p.z-20)>.3f)return false;
 V q=p-barrelSite(),axis=barrelAxis();float z=dot(q,axis);
 V radial=q-axis*z;
 float dist=len(radial);
 if(kind==GLASS&&dist<.0421f&&z>.018f&&z<.033f){
  // Smooth normals on the asphere are authored in double precision.
  n=g;albedo=V(.001,.0012,.0014);rough=.011f;f0=V(.041,.043,.045);metal=0;
  return true;
 }
 if(kind==IRON&&dist<.0583f&&z>-.012f&&z<.105f){
   // Lampblack on the inner hood and stop. Preserve rubbed profile highlights.
   float speck=fb(q*870.f);
   n=g;rough=.67f+.15f*speck;metal=0;f0=.019f;
   albedo=base*(.47f+.79f*speck);
 }
 if(kind!=BRASS)return false;
 // Mesh pigment includes oxide, pits, screw-head stains, nicks and edge wear.
 // Calibrate conductor response against the high points of the actual alloy.
 float copper=sat((base.x-.085f)/.62f);
 float brass=sat((base.y-.033f)/.42f);
 float fresh=sqrtf(copper*brass);
 float coat=fb(q*66.f),speck=fb(q*780.f);
 float tarnish=sat(.83f*(1-fresh)+.79f*(coat-.46f)+.34f*(speck-.49f));
 V oxide=mix(V(.19f,.059f,.019f),V(.036f,.069f,.046f),S(.68f,.845f,coat+.3f*(speck-.5f)));
 V clean=V(.921f,.733f,.394f)*(.84f+.16f*fresh);
 // Work marks follow the lathe rather than the surface parameterization.
 V u=unit(cross(axis,radial)),v=unit(cross(g,u));
 float a=dot(g,axis),s=z*sqrtf(fmaxf(.00001f,1-a*a))-dist*a;
 float grain=noise(V(s*3840.f,31.f*radial.x,77.f*radial.z));
 float scan=1-S(.00012f,.00059f,fp);
 float line=(grain-.5f)*scan;
 float rub=(noise(q*135.f)-.5f)*.14f;
 float scratch=S(.822f,.978f,noise(V(dot(q,V(.61f,.31f,.729f))*2740.f,166.f*z,152.f*dist)))*scan;
 float polish=sat(1-tarnish-.16f*scratch+rub);
 float pin=S(.841f,.99f,speck)*scan;
 float dust=S(.68,.83,noise(q*1177.f)+.22f*(coat-.5f))*S(.11f,.85f,g.z);
 rough=.143f+.365f*(1-polish)+.08f*line+.14f*pin+.28f*dust;
 f0=mix(clean,oxide,tarnish*(.74f+.26f*tarnish));
 f0=mix(f0,V(.046f),dust*.57f);
 metal=sat(.97f-.53f*tarnish-.46f*dust);
 albedo=mix(oxide,base,.48f)+V(.031f,.027f,.02f)*dust;
 n=unit(g+v*(.041f*line+.022f*scratch)+u*(.009f*(speck-.5f)+.005f*rub));
 return false;
}
// Deform the timber texture coordinates with the plank, even when the hull
// pitches. Scratches and dried mud belong to material points on the boat.
RT_DEVICE mat1848::Surface boatWood(V p,V g,V d,U kind,V base,float radius){
 V o=p-sc.origin;
 V q=V(dot(o,sc.bow),dot(o,sc.port),dot(o,sc.up));
 float x=q.x,a=x/2.71f,w=.881f-.85f*powf(fabsf(a),a>0?2.2f:3.5f);
 float z=.494f+.078f*a*a+.21f*sq(a*a)*(a>0?1:.51f);
 float sign=q.y<0?-1.f:1.f;
 bool clamp=fabsf(q.z-z)<.11f&&fabsf(fabsf(q.y)-w)<.147f&&fabsf(a)<1.02f;
 float dy=clamp?-sign*copysignf(.85f*(a>0?2.2f:3.5f)/2.71f*powf(fabsf(a),a>0?1.2f:2.5f),a):0.f;
 float dz=clamp?(.156f*a+.84f*a*a*a*(a>0?1:.51f))/2.71f:0.f;
 V U=unit(sc.bow+sc.port*dy+sc.up*dz),T=unit(cross(sc.up,U)),H=unit(cross(U,T));
 float along=clamp?x*(1+.078f*powf(fabsf(a),2.4f)):x;
 V r=V(along,q.y-(clamp?sign*w:0.f),q.z-(clamp?z:0.f));
 V gn(dot(g,U),dot(g,T),dot(g,H)),dn(dot(d,U),dot(d,T),dot(d,H));
 V N=toWorld(gn),P=toWorld(r);
 mat1848::Plane pl=mat1848::plane(P,N);
 mat1848::Surface s=mat1848::plain(N,base);
 if(kind==TIMBER||kind==PAINT||kind==PLANK){
  // Tangential wear along the bend and dark seepage at oxidised nails.
  pl.u=toWorld(X);pl.x=r.x;
  if(fabsf(gn.z)>.59f){pl.y=r.y;pl.v=toWorld(Y);}
  else {pl.y=r.z;pl.v=toWorld(Z);}
  s=mat1848::timber(pl,N,base,radius,181,kind,false);
  s=mat1848::figuredWood(s,pl,radius,181,.9f);
  if(kind==PAINT)s=mat1848::leadWear(s,pl,pl,radius,181,true,false,false);
  float wear=fb(r*V(11,63,71)),grain=fb(r*V(5,360,360)+V(0,1,3)*noise(r*9)*.8f);
  float rub=clamp?S(.005,.041,r.z)*S(.26,.72,wear):0.f;
  float fastener=fabsf(fract((q.x+2.71f)/(5.42f/32)+.5)-.5)*(5.42f/32);
  float dr=expf(-sq(fastener/.017f)-sq(r.y/.022f));
  float iron=clamp?dr*(.3f+.64f*wear):0.f;
  V basePigment=s.albedo;
  basePigment*=1.f+(grain-.5f)*.38f+.28f*(wear-.5f);
  basePigment=mix(basePigment,V(.204f,.131f,.067f),rub*.54f);
  s.albedo=mix(basePigment,V(.035f,.016f,.012f),iron*.91f);
  s.roughness=mix(s.roughness,.37f,rub);
 }else if(kind==ROPE){
  s=mat1848::hemp(pl,N,base,radius,441);
 }else if(kind==IRON||kind==BRASS){
  s=mat1848::metal(pl,N,base,radius,345,kind==BRASS,false);
 }
 V local=internal(s.normal);
 s.normal=toWorld(unit(U*local.x+T*local.y+H*local.z));
 return s;
}
