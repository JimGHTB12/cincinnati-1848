// Owen-style scrambling of base-2 digital nets. Multiplication by an odd
// integer preserves each low-order prefix. Reverse the bits before and after
// mixing, so the transformation preserves sample stratification.
struct Sampler {
 U sample,pixel;
 RT_DEVICE float q(unsigned dimension)const{
   U z=__brev(sc.net[(sample&8191u)*20+dimension]);
   U key=hash32(pixel+dimension*0xb5297a4du);
   z^=z*0x3d20adeau;z+=key;z*=1|(key>>16);
   z^=z*0x05526c56u;z^=z*0x53a22864u;
   return ((__brev(z)>>8)+.5f)*0x1p-24f;
 }
};
struct Gaze{V o,d;float footprint;};
RT_DEVICE Gaze viewray(Sampler rng,int x,int y,float t){
 V eye=mix(sc.a.eye,sc.b.eye,t),aim=mix(sc.a.aim,sc.b.aim,t);
 float px=sc.a.width/sc.w;
 V f=unit(aim-eye);
 V right=unit(cross(f,Z));float roll=mix(sc.a.roll,sc.b.roll,t);
 right=right*cosf(roll)+cross(right,f)*sinf(roll);
 V up=cross(right,f);
 float u=x+rng.q(0)-.5f*sc.w;
 float v=.5f*sc.h-y-rng.q(1);
 V d;
 if(sc.endAzimuth>sc.startAzimuth){
   px=(sc.endAzimuth-sc.startAzimuth)/sc.w;
   float az=sc.startAzimuth+px*(u+.5f*sc.w);
   eye=V(290,-509.3,20.32);right=V(cosf(az),-sinf(az),0);
   d=unit(V(sinf(az),cosf(az),tanf(sc.axisElevation)+v*px));
 }else{
   V s=f+right*(u*px)+up*(v*px);float inv=rsqrtf(dot(s,s));d=s*inv;
   px*=inv;
 }
 // The frame maps the available field. Each direction is resolved with
 // foveal optics, not the much coarser peripheral task acuity of a fixed eye.
 float angle=tau*rng.q(2);
 int j=min(127,int(128*sqrtf(rng.q(3))));
 float4 optics=sc.ocular[j];
 V radial=unit(right-d*dot(right,d));
 radial=radial*cosf(angle)+cross(radial,d)*sinf(angle);
 // Photopic luminance quadrature of the three backward-traced wavebands.
 // Retain full spectral transport along every path. Geometry samples share
 // a spectral position across cone channels, avoiding colour fireflies.
 float band=rng.q(5);
 float slope=band<.3459682205f?optics.y:(band<.9484748948f?optics.z:optics.w);
 return {eye+radial*optics.x,unit(d+radial*slope),px};
}
