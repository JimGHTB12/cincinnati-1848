#include "yawl.h"
#include "interchange.h"
void makeWorld(Scene&s){loadCam();packets();panel({-1000,0,0},X*2000,V(0,100,.148*100),M(0x998371,GROUND));}
void stepWorld(Scene&s,int shot){place(s.time);if(!yawl.t.empty())yawlMotion(s);}
Cam camera(int shot,float t){
 if(shot==0)return productionCam(t);
 if(shot==1)return {{29-t*1.9f,-54,2.05},{-14,-11,5.5},1.2,59,.015,0};
 if(shot==2)return {{8-t,-35,2.7},{-26,-16,4.8},.91,37,.018,0};
 return {{35,-157,13},{0,0,8},1.21,159,.02,0};
}
