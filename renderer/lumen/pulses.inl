// Rare-path audit before any response transfer or reconstruction. This is
// write only. No decision in the estimator depends on a measured threshold.
RT_DEVICE void pulse48(V c,V p,U first,U kind,int bounce,U event,float rough,Sampler rng){
 if(!sc.events||fmaxf(c.x,fmaxf(c.y,c.z))<32.f)return;
 U j=atomicAdd(&sc.events->count,1u);if(j>=maxPulses)return;
 auto pos=optixGetLaunchIndex();U work=pos.x+pos.y*optixGetLaunchDimensions().x;
 U idx=sc.indices?sc.indices[work]:work;
 sc.events->rows[j]={idx,rng.sample,first,kind,U(bounce),event,rough,toWorld(p),c};
}
