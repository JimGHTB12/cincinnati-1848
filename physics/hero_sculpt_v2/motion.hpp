#pragma once
namespace sculpt31 {
constexpr Basis pinion{{291.038037651452,19.95193926270027,510.65785363335704},
 {-.8830424773124539,.14152326623023775,.4474451344884751},
 {.12624168705953742,.9899349297380738,-.06396773665557172},
 {-.45199449079634385,0,-.89202072862112}};
inline V roll(V p,double a){
 return {p.x,p.y*cos(a)-p.z*sin(a),p.z*cos(a)+p.y*sin(a)};
}
struct Motion {
 double turn,load,alpha;
 V shift;
 explicit Motion(double t){
  turn=smooth((t-1.26)/.3);
  load=smooth((t-1.22)/.04)*smooth((1.87-t)/.05);
  alpha=.24-.463*turn;
  double enter=1-smooth((t-.689)/.547),exit=smooth((t-1.937)/.534);
  shift=V{249,41,61}*enter+V{228,102,81}*exit
       +V{0,22,8}*sin(pi*enter)+V{0,7,10}*sin(pi*exit);
 }
 V move(V p)const{
  // Extend the hand into the foreground, away from the plane of the log.
  double sweep=.408*smooth((p.x-7)/26)*smooth((239-p.x)/118);
  p=yaw(sweep)(p-X*5)+X*5;
  double twist=alpha*(1.-.58*smooth((p.x-48)/138));
  return roll(p+Y*27.95,twist)+shift;
 }
};
}
