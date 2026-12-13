#pragma once
// The architecture owns a single skin per light. The thin-dielectric fit
// and crown waves are shared code supplied by the shader seat.
D bool inRoom1848(V p) {
 return p.x>9.f&&p.x<150.f&&p.z>-82.f&&p.z< -76.f&&p.y>15.f&&p.y<27.f;
}
D V through1848(V o,V d,float footprint) {
 // The short-circuit traversal has no material payload. Request closest-hit
 // for the first and second sash from inside the building only.
 if(!inRoom1848(o)||d.z<.015f)return hit(o,d,true).t>=1.e6f?v(1.f):v(0.f);
 V trans=v(1.f);
 for(int i=0;i<3;i++) {
   auto hitSheet=hit(o,d);
   if(hitSheet.t>=1.e6f)return trans;
   V q=o+d*hitSheet.t;
   if(!mat1848::cassillySheet(hitSheet.mat>>24,q))return v(0.f);
   V normal=dot3(hitSheet.n,d)<0?hitSheet.n:-hitSheet.n;
   trans=trans*mat1848::thinPane(q,normal,-d,footprint,hitSheet.id&0xffffffu).T;
   o=q+d*.00019f;
 }
 return v(0.f);
}
D bool panePath1848(unsigned k,V p,V n,float fp,unsigned id,V& o,V& d,unsigned& seed,V& throughput) {
 if(!mat1848::cassillySheet(k,p))return false;
 auto q=mat1848::thinPane(p,n,-d,fp,id&0xffffffu);
 float probability=fminf(.99999f,fmaxf(.00001f,q.probability));
 if(rng(seed)<probability) {
   V reflected=d-q.normal*(2.f*dot3(d,q.normal));
   if(dot3(reflected,n)<=0.f)reflected=d-n*(2.f*dot3(d,n));
   d=reflected;
   o=p+n*.00022f;
   throughput=q.R*(1.f/probability);
 }else{
   // Straight-through mean exit direction of a parallel sheet.
   o=p-n*.00022f;
   throughput=q.T*(1.f/(1.f-probability));
 }
 return true;
}
