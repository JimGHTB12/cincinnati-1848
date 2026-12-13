#pragma once
// Include after #12 crown_glass.cuh. UV sentinels exist ONLY on registered
// single skins. No unregistered props, transoms, or legacy k6 materials
// acquire edge dirt from triangle barycentrics.
namespace pane37 {
M48 mat1848::Pane sample(float3 p,float3 n,float3 view,
                          float fp,unsigned seed,float u,float v) {
    if(u> -60.f || v> -60.f)return mat1848::thinPane(p,n,view,fp,seed);
    float w=floorf(-u),h=floorf(-v);
    float x=(-u-w-.25f)*.002f*w;
    float y=(-v-h-.25f)*.002f*h;
    mat1848::PaneEdges e={fmaxf(0.f,x),fmaxf(0.f,.001f*w-x),
                          fmaxf(0.f,y),fmaxf(0.f,.001f*h-y)};
    return mat1848::thinResolvedPane(p,n,view,fp,seed,e);
}
}
