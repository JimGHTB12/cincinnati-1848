// Trowbridge-Reitz visible-normal importance sampling. A sample from this
// distribution has bounded weight even as a reflection becomes grazing.
RT_DEVICE V ggxDir(V d,V n,float rough,float a0,float r0){
 V u=unit(cross(fabsf(n.z)>.97f?X:Z,n)),v=cross(n,u);
 float alpha=fmaxf(.009f*.009f,rough*rough);
 V w=unit(V(-alpha*dot(u,d),-alpha*dot(v,d),-dot(n,d)));
 V t=w.z>.99999f?X:unit(V(-w.y,w.x,0)),b=cross(w,t);
 float a=tau*a0,r=sqrtf(r0),x=r*cosf(a),y=r*sinf(a);
 y=mix(sqrtf(fmaxf(0,1-x*x)),y,.5f+.5f*w.z);
 V m=t*x+b*y+w*sqrtf(fmaxf(0,1-x*x-y*y));
 V h=unit((u*m.x+v*m.y)*alpha+n*fmaxf(m.z,0.f));
 return reflect(d,h);
}
RT_DEVICE float smithLambda(float cosTheta,float alpha2){
 float q=cosTheta*cosTheta;
 return .5f*(sqrtf(1.f+alpha2*(1-q)/fmaxf(q,1e-10f))-1.f);
}
RT_DEVICE float shine(V n,V d,V sun,float rough,float f0){
 V h=unit(sun-d);float l=dot(n,sun),v=-dot(n,d);
 if(l<=0||v<=0)return 0;
 float a=sq(sq(rough)),nh=sat(dot(n,h));
 float F=mix(f0,1.f,pow5(1-sat(dot(h,sun))));
 V tangent=cross(n,h);
 float Dpi=a/sq(dot(tangent,tangent)+a*nh*nh);
 float G=1.f/(1.f+smithLambda(l,a)+smithLambda(v,a));
 return F*Dpi*G/(4*v);
}
// The finite solar disc is narrow next to a rough dielectric lobe.
// For near-delta metals, sample the visible normal instead of the disc.
// Both estimators integrate the same unobstructed incident solid angle.
RT_DEVICE V directedSolar(V n,V d,V face,V sun,float rough,V f0,float a,float b,V &shadowDir){
 shadowDir=sun;
 if(rough<.045f){
    V l=ggxDir(d,n,rough,a,b);
    float nl=dot(n,l),nv=-dot(n,d);
    if(nl<=0||nv<=0||dot(face,l)<=0||dot(l,sc.sun)<.9999891888f)return 0;
    shadowDir=l;
    float v2=sq(sq(rough)),lv=smithLambda(nv,v2),ll=smithLambda(nl,v2);
    V f=mix(f0,V(1),pow5(1-sat(dot(unit(l-d),l))));
    return f*((1+lv)/(1+ll+lv)*46270.f);
 }
 if(dot(face,sun)<=0)return 0;
 V F=mix(f0,V(1),pow5(1-sat(dot(unit(sun-d),sun))));
 return F*shine(n,d,sun,rough,1.f);
}
