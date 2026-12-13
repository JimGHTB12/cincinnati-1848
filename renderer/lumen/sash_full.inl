#pragma once
// Conditional angular proposal. World XYZ -> Lumen (X,-Z,Y).
// This sampler introduces no light, geometry or additional shadow rays.
// Keep the SAME finite sun sample for the path and its glass connection.
// Include after Lumen's ggx.inl, glass.inl and around().
// ggxDir(-sun, sheet, ...) is the ray LEAVING the window toward the
// receiver. The camera path travels from receiver to window. Use its
// negative, and recover the same half vector with normalize(sun-r).
namespace sash02 {
struct Guide { V sheet; float alpha,prob; };
struct Terms { V specular; float wide; };
RT_DEVICE Guide proposal(V p,V n,V sun){
    if(sc.quality<3)return {Y,0,0};
    V front=V(sun.x,-sun.y,sun.z);
    if(sun.y<-.02f&&dot(n,front)>-.085f){
        bool quay=p.y>68.f&&p.y<76.31f&&paneBounds(p,front,12.f,76.1775f,.114f,
                                                10.499f,148.501f,15.799f,26.001f);
        bool street=(sc.rooms&1)&&p.y>543.f&&p.y<554.46f&&paneBounds(p,front,14.f,552.615f,1.837f,
                                                -310.01f,-9.99f,28.32f,45.01f);
        if(quay||street){
#ifdef SASH02_PRIOR
            float alpha=quay?.0345f:.0209f;
#else
            float alpha=quay?.0284f:.0171f;
#endif
            return {-Y,alpha,.25f};
        }
    }
    // Other market windows face west and subtend much smaller solid angles.
    if(p.x>-320.f&&p.x<0&&p.y>495.f&&p.y<550.f&&p.z>23.f&&p.z<45.f&&
            sun.x<-.02f&&dot(n,V(-sun.x,sun.y,sun.z))>-.08f)
        return {-X,.027f,.045f};
    return {Y,0,0};
}
// Projected GGX NDF times pi. Cross-product form retains shallow slopes.
RT_DEVICE float dPi(V m,V h,float a2){
    V v=cross(m,h);
    float z=dot(m,h);
    float q=dot(v,v)+a2*z*z;
    return a2/fmaxf(1.e-24f,q*q);
}
RT_DEVICE float guidePi(Guide g,V sun,V r){
    if(g.prob<=0)return 0;
    V v=sun-r;
    if(dot(g.sheet,v)<=0)return 0;
    float mu=dot(g.sheet,sun),a2=g.alpha*g.alpha;
    // The below-sheet tail is part of the GGX visible-normal pushforward.
    // No retries or conditioning on geometry, coverage or shadow visibility.
    return dPi(g.sheet,unit(v),a2)/(4*mu*(1+smithLambda(mu,a2)));
}
RT_DEVICE V draw(Guide g,V n,V d,V sun,float rough,float sp,float choose,float u,float v){
    if(choose<g.prob)return -ggxDir(-sun,g.sheet,sqrtf(g.alpha),u,v);
    if(choose<g.prob+(1-g.prob)*sp)return ggxDir(d,n,rough,u,v);
    float a=u*tau;
    return n*sqrtf(1-v)+around(n,cosf(a),sinf(a))*sqrtf(v);
}
// Call for nd,nv>0 and a valid geometric face. Multiply wide by the
// complete broad pi*BRDF at this direction, including any diffuse remainder.
// specular is SS alone. No additional division by sp or (1-sp).
RT_DEVICE Terms balance(Guide g,V n,V d,V r,V sun,float rough,float sp,float nv,float nd,V f0){
    V h=unit(r-d);
    float a2=sq(sq(rough));
    float lv=smithLambda(nv,a2),ll=smithLambda(nd,a2);
    float density=dPi(n,h,a2)/(4*nv*(1+lv));
    float pdfPi=(1-g.prob)*((1-sp)*nd+sp*density)+g.prob*guidePi(g,sun,r);
    V fresnel=mix(f0,V(1),pow5(1-sat(dot(h,-d))));
    return {fresnel*(density*(1+lv)/((1+lv+ll)*pdfPi)),nd/pdfPi};
}
} // namespace sash02
