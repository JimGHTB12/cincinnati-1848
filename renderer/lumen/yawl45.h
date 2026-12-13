#pragma once
// Host only. Recover the differential frame for the welded, three-ply
// 34 mm painter. Uploaded positions, triangle order and ABI are unchanged.
// The two accepted grids are the solved #17 cage and #36's paired half-knots.
namespace yawl45 {
struct Lay {int face,first,rows,width;};
inline Lay locate(int nv,int nt,const uint3* f,const uchar4* c){
 for(int i=0;i<nt;i++){
    if(c[i].w!=15 || f[i].y!=f[i].x+1)continue;
    int w=int(f[i].z)-int(f[i].x)-1;
    if(w!=42 && w!=84)continue;
    int rows=w==42?2356:4711,first=int(f[i].x);
    if(first<0||first+rows*w>nv||i+2*(rows-1)*w>nt)continue;
    bool ok=true;
    for(int j=0;j<(rows-1)*w && ok;j++){
      unsigned a=first+j,b=(j%w==w-1?a+1-w:a+1);
      auto x=f[i+2*j],y=f[i+2*j+1];
      ok=c[i+2*j].w==15 && c[i+2*j+1].w==15 &&
         x.x==a && x.y==b && x.z==b+w && y.x==a && y.y==b+w && y.z==a+w;
    }
    if(ok)return {i,first,rows,w};
 }
 return {-1,0,0,0};
}
// dst points to the first *appended* triangle. Unrecognised grids remain flat.
inline int prepare(Lay a,const V* v,Tri* dst,V* corners){
 if(a.face<0)return 0;
 int w=a.width;
 auto at=[&](int i,int j){return v[a.first+std::clamp(i,0,a.rows-1)*w+(j+w)%w];};
 std::vector<V> normals(a.rows*w);
 std::vector<float> arc(a.rows,0);
 V prev(0);
 for(int i=0;i<a.rows;i++){
    V center(0);
    for(int j=0;j<w;j++){
      center+=at(i,j);
      normals[i*w+j]=unit(cross(at(i,j+1)-at(i,j-1),at(i+1,j)-at(i-1,j)));
    }
    center*=1.f/w;
    if(i)arc[i]=arc[i-1]+len(center-prev);
    prev=center;
 }
 int count=0;
 for(int i=0;i<a.rows-1;i++)for(int j=0;j<w;j++){
    int m=i*w+j,b=i*w+(j+1)%w,idx=a.face+2*m;
    int ids[]={m,b,b+w,m,b+w,m+w};
    for(int q=0;q<2;q++){
       Tri& t=dst[idx+q];
       V g=unit(cross(t.b-t.a,t.c-t.a));
       for(int k=0;k<3;k++){
          int id=ids[3*q+k];
          V n=normals[id];
          // Keep the real groove. Reject reversed limits on pinched bends.
          if(dot(n,g)<.70f)n=g;
          corners[3*(idx+q)+k]=n;
          // Continuous arc and unwrapped circumferential fraction. The
          // cable model uses integer angular harmonics across the seam.
          t.uv[k]={arc[id/w],float(j+(id%w!=j))/w};
       }
       count++;
    }
 }
 return count;
}
}
