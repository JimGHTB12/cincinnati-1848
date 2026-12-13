#pragma once
#include "../../modules/arch_interiors_glass/pane37.cuh"
// Face classifier must be identical for eye, shadow and secondary rays.
// Enabled only for the matching #06 single-interface room meshes.
RT_DEVICE bool fanlight37(int k,float3 p,float u,float v){
    return k==6 && u< -60.f && v< -60.f &&
           p.x>=15.1f && p.x<=119.1f && p.y>=14.25f && p.y<=16.1f &&
           p.z>=-76.82f && p.z<=-76.52f;
}
RT_DEVICE bool pane(Hit h,V p){
 auto pt=toWorld(p);
 return mat1848::cassillySheet(h.k,pt) ||
        ((sc.rooms&1) && fanlight37(h.k,pt,h.u,h.v)) ||
        ((sc.rooms&1) && mat1848::streetSheet(h.k,pt,toWorld(h.ng))) ||
        ((sc.rooms&2) && mat1848::riverSheet(h.k,pt,toWorld(h.ng),bool(sc.rooms&4)));
}
RT_DEVICE bool paneBounds(V p,V d,float far,float center,float half,
                          float xmin,float xmax,float ymin,float ymax){
 float inv=1.f/d.y, t=(center-p.y)*inv,pad=half*fabsf(inv);
 if(t< -pad||t>far+pad)return false;
 V q=p+d*t;
 return q.x>=xmin-pad&&q.x<=xmax+pad&&q.z>=ymin-pad&&q.z<=ymax+pad;
}
RT_DEVICE V visibility(V p,V d,float far,float fp,bool fine=false){
 bool sash=paneBounds(p,d,far,76.1775f,.114f,10.499f,148.501f,15.799f,26.001f);
 if(sc.rooms&1)sash|=paneBounds(p,d,far,552.615f,1.837f,-310.01f,-9.99f,28.32f,45.01f);
 if(sc.rooms&1){
    // Conservative slab for the charted shop transoms only.
    sash|=fabsf(d.y)<1.e-8f ? fabsf(p.y-76.67f)<=.152f :
          paneBounds(p,d,far,76.67f,.152f,15.099f,119.101f,14.249f,16.101f);
 }
 if(sc.rooms&2)sash|=paneBounds(p,d,far,-14.8f,4.61f,34.09f,49.91f,2.89f,13.61f);
 if(!sash)return blocked(p,d,far,fine?.000003f:.00019f)?V(0):V(1);
 V trans=1;
 #pragma unroll 1
 for(int j=0;j<7;j++){
    Hit h=trace(p,d,far,false,(fine&&j==0)?.000003f:.00018f);
    if(h.d>=far)return trans;
    p+=d*h.d;
    if(!pane(h,p))return 0;
    auto layer=pane37::sample(toWorld(p),toWorld(h.n),toWorld(-d),fp,0u,h.u,h.v);
    trans*=V(layer.T);
    far-=h.d+.00033f;p+=d*.00033f;
 }
 return 0;
}
