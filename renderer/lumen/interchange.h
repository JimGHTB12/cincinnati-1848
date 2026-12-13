#pragma once
#include "geom.h"
// Shared X east, Y vertical, Z south -> working X east, Y inland, Z vertical.
V into(V p){return {p.x,-p.z,p.y};}
struct Key{float t;V p,q;float fov,focus,a,roll,shot;};
Key camkeys[1440];
void loadCam(){
 FILE* file=fopen("../../director/camera.bin","rb");
 if(!file||fread(camkeys,sizeof(Key),1440,file)!=1440)abort();
 fclose(file);
}
Cam productionCam(float t){
 float f=clamp(t*24.f,0.f,1439.f);int i=roundf(f),j=clamp(i+(f>i?1:-1),0,1439);
 Key a=camkeys[i],b=camkeys[j];float u=a.shot==b.shot?fabsf(f-i):0;
 return {into(mix(a.p,b.p,u)),into(mix(a.q,b.q,u)),2*tanf(a.fov*pi/360),mix(a.focus,b.focus,u),a.a,mix(a.roll,b.roll,u)};
}
