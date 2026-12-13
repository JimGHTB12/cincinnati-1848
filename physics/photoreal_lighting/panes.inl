#pragma once
// ONLY for the closed, dark-backed street sashes in the frozen Pulse model.
// Real single-skin rooms use thinPane transmission and through-sheet shadows.
namespace glazing32 {
RT_DEVICE bool backed(Hit h,V p,V g){
    return h.k==GLASS && p.x> -310 && p.x< -10 && p.z>28.33f && p.z<45 &&
           p.y>550.78f && p.y<554.45f && fabsf(g.y)>.92f;
}
// Differential of a sum of small installation bow, a cylindrical draw
// wave and a faint curved cord. Scales are metres. Grain is anchored to
// the sheet in world coordinates and fades below the pixel footprint.
RT_DEVICE V normal(V p,V g,float fp){
    float x=p.x+240.f,y=p.z-32.f;
    float u=7.1f*x+3.6f*y, v=18.5f*x-4.4f*y;
    float r=sqrtf(sq(x+1.06f)+sq(y+.18f)+.05f);
    float a=.00148f*cosf(u)*mat1848::resolved(fp,.79f);
    float b=.00091f*cosf(v)*mat1848::resolved(fp,.33f);
    float c=.000061f*87.f*cosf(87.f*r)*mat1848::resolved(fp,.072f)/r;
    V grad(7.1f*a+18.5f*b+c*(x+1.06f),0,3.6f*a-4.4f*b+c*(y+.18f));
    return unit(g-(grad-g*dot(grad,g))*copysignf(1.f,g.y));
}
RT_DEVICE float sheetR(float mu) {
    constexpr float eta=1.517f;
    float ct=sqrtf(1.f-(1.f-mu*mu)/(eta*eta));
    float rs=sq((mu-eta*ct)/(mu+eta*ct));
    float rp=sq((eta*mu-ct)/(eta*mu+ct));
    return mat1848::slabBand(rs,rp,expf(-.003f*2.4f/ct)).reflectance;
}
}
