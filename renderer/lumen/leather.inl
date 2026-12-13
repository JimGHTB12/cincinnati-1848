// Millimetre grain crests, polish across the strap's central rub track,
// interrupted edges in the hide. Work in the moving material tangent plane.
RT_DEVICE mat1848::Surface wornHarness(Hit h,V g,float fp,V base){
 using namespace mat1848;
 V T=decodeUnit(h.axis);T=unit(T-g*dot(T,g));V B=cross(T,g);
 mat1848::Plane pl={toWorld(T),toWorld(B),h.u,h.v};
 auto s=mat1848::costume(24,toWorld(g),base);
 float x=h.u,y=h.v;
 float oil=grain(x,y,9.f,fp,89u);
 float crease=fibers(x,y+.032f*oil,6.f,72.f,fp,74u);
 float rub=fibers(x,y,4.f,47.f,fp,51u);
 float fold=fibers(x,y,138.f,21.f,fp,644u);
 float grain0=grain(x,y,344.f,fp,56u);
 float damage=ramp(.21f,.47f,crease+.52f*rub+.31f*grain0);
 s.albedo=blend(scale(base,1.f+.31f*oil+.27f*crease+.36f*fold+.21f*grain0),
                    mat1848::rgb(.148f,.073f,.032f),.33f*damage);
 s.normal=bump(s.normal,pl,.102f*fold+.13f*grain0,.08f*crease+.09f*rub);
 s.f0=grey(.038f+.007f*oil);
 s.roughness=.405f+.16f*crease+.2f*damage-.14f*rub-.12f*oil;
 return s;
}
