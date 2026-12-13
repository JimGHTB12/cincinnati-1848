// Directional radiance in indirect paths. Project onto the advecting upper
// part of the column for angular parallax, using the clear-air solution at
// the actual angle and an independent integral of the cloud residual.
RT_DEVICE V scatteredSky(V p,V d){
 if(!sc.cloudIntegral||d.z<=.023f)return environment(p,d);
 auto air=(const atm1848::Scene*)sc.atmo;
 V clear=atm1848::clearSky(air,toWorld(d));
 V q=unit((p-sc.skyOrigin)*d.z+d*(air->base+.48f*atm1848::thickness-p.z));
 float u=atan2f(-q.y,q.x)/tau;
 float v=fminf(.9986979167f,fmaxf(.0013020833f,asinf(sat(q.z))*(2/pi)));
 float4 v4=tex2D<float4>(sc.cloudIntegral,u,v);
 V c=clear+V(v4.x,v4.y,v4.z);
 return V(fmaxf(0,c.x),fmaxf(0,c.y),fmaxf(0,c.z));
}
RT_DEVICE V halfLight(V n){return sc.skyLight*(.5f+.5f*n.z);}
#include "shoals.inl"
RT_DEVICE V rippleScatter(V p,V n,V d,V sun,float mu,float foam,V& beam,U&seed,bool bounce,float fp=0){
 beam=blocked(p+n*.00036f,sun,750)?V(0):sunPower(p);
 V sunBelow=beam;
 if(sc.river){
    float4 wh=ohio::hydro(sc.river,p.x,-p.y);
    V source=internal(ohio::shadowOrigin(toWorld(p),toWorld(d),toWorld(sun),wh.z,wh.w,rand1(seed)));
    sunBelow=blocked(source,sun,750)?V(0):sunPower(p);
 }
 // Water in the hold's shadow receives only the unoccluded sky. Estimate
 // this integral using explicit ray visibility in the near shore reach.
 V ambient=halfLight(n);
 if(p.y>-55.f&&p.y<1.f||p.y< -332.f&&p.y> -460.f){
    V w=cosineDir(n,seed);
    ambient=w.z>0&&!blocked(p+n*.0006f,w,1300)?scatteredSky(p,w):V(0);
 }
 V incident=ambient+sunBelow*sat(dot(sun,n));
 V scatter=sc.river?V(wm26::body(ohio::hydro(sc.river,p.x,-p.y),mu,-dot(d,sun),incident)):V(.067,.069,.034)*incident;
 if(sc.river&&!bounce&&fp<.068f){
   float4 flow=ohio::hydro(sc.river,p.x,-p.y);
   if(ohio::nearObject(sc.river,toWorld(p),flow.z,fp))
      scatter=belowSurface(p,n,d,sun,incident,flow,fp,scatter,false);
 }
 return mix(scatter*(1-ohio::fresnel(mu)),incident*.69f,foam);
}
#include "crest.inl"
RT_DEVICE bool bounceWater(V& o,V& d,Hit&h,V sun,float angle,float limit,U&seed,
                           Spectrum &beta,V&result,float&fp){
 if(!sc.river||d.z>=-1.e-5f||o.z<=0)return false;
 float t=-o.z/d.z;
 if(t>h.d+.46f/(-d.z)||t>limit)return false;
 V coarse=o+d*t;
 if(coarse.x< -830.f||coarse.x>2620.f)return false;
 float4 bx=ohio::bank(sc.river,coarse.x);
 if(-coarse.y<bx.x-2.f||-coarse.y>bx.y+2.f)return false;
 float4 w;
 if(!ohio::intersect(sc.river,toWorld(o),toWorld(d),sc.time,angle,t,w)||t>=h.d)return false;
 V p=o+d*t;
 auto path=crestPath(p,d,w,sun,angle,fp+angle*t,seed,false,limit);
 result+=beta.expose(1,path.add);
 float retain=fmaxf(.08f,path.weight);
 if(!path.weight||rand1(seed)>retain){h.d=-1;return true;}
 beta.filter(V(path.weight/retain));
 o=path.o;d=path.d;h=path.end;
 fp+=(t+path.travel)*angle;
 return true;
}
