#pragma once
// Include once in roof.cpp, after digit31.hpp. The final seam split has
// distinct indices but shared normals and positions on the keratin rim.
// Encode only that material's two distal coordinates. All skin and cloth
// retain their original coordinates, including the folded skin charts.
extern "C" int plate49(int n,const int* inverse,float* uv){
 if(n<=0||!inverse||!uv)return -1;
 const auto& rest=hm31::mesh(3).rest;
 int changed=0;
 for(int i=0;i<n;i++){
  float* pair=uv+2*i;
  if(!(pair[0]>17.6f&&pair[0]<18.4f))continue;
  if(unsigned(inverse[i])>=rest.size())return -2;
  auto p=rest[inverse[i]];
  int k=p.x>52?0:p.x>13?1:p.x>-26?2:p.x>-53?3:4;
  auto q=hm31::Nail(k).coords(p);
  auto local=hm31::plateUV(k,q);
  double u=local.x,v=local.y;
  if(!(u>=-1.5&&u<=1.5&&v>=-1.5&&v<=1.5))return -3;
  // Distinct island within the existing k14 U18 tag. A 12 mm virtual
  // width keeps the material footprint close to the anatomical one.
  pair[0]=float(18.125+.006*u);pair[1]=float(.006*v);
  ++changed;
 }
 return changed;
}
