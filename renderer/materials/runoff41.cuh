#pragma once
#include "common.cuh"
namespace mat1848 { namespace cw41 {
// On a vertical face d = sourceY - worldY, dx = u - sourceU. All lengths
// in metres, source is the peak incident concentration, fp is pixel width.
// Apply these fields IN PLACE OF washLine/rainRake, never on top of them.
struct Flow { float rinse,oxide; };
struct Solute {
    float dispersion;  // transverse D / downstream velocity, metres
    float convert;     // rate per metre of dissolved -> precipitating
    float removal;     // rate per metre of precipitating -> retained
    float preformed;   // fraction already precipitating at the outlet
};
M48 Solute iron()   { return Solute{.00021f,1.86f,.604f,.32f}; }
M48 Solute tannin() { return Solute{.00036f, .82f,.318f,.14f}; }

// Exact integral of lateral slope m + a cos(phase + 2 pi d / period).
// Phase belongs to the SOURCE, not the evaluation point or the pixel.
// The half-angle form retains precision for tiny positive d.
M48 float driftPath(float drop,float meanSlope,float rippleSlope,float period,float phase){
    float d=fmaxf(0.f,drop);
    float h=3.141592654f*d/fmaxf(period,.0001f);
    float sinc=h<.001f?1.f-h*h/6.f:sinf(h)/h;
    return d*(meanSlope+rippleSlope*cosf(phase+h)*sinc);
}
// Dissolved and precipitating species share a convected heat kernel.
// dF/dd=-kF, dP/dd=kF-bP in the moving frame, F+P+retained=1.
// For nearly equal rates use the removable limit of the divided difference.
M48 float precipitate(float d,Solute s){
    float dk=(s.convert-s.removal)*d;
    float slow=expf(-fminf(s.convert,s.removal)*d);
    float x=fabsf(dk);
    float ratio=x<.01f?1.f-x*(.5f-x*(1.f/6.f-x/24.f)):(1.f-expf(-x))/x;
    return s.preformed*expf(-s.removal*d)+(1.f-s.preformed)*s.convert*d*slow*ratio;
}
M48 Flow transport(float dx,float drop,float drift,float width,float source,float fp,Solute s){
    if(drop<0.f||source<=0.f||width<=0.f)return Flow{0,0};
    float v=width*width+2.f*s.dispersion*drop+fp*fp/12.f;
    float inv=1.f/sqrtf(v),z=(dx-drift)*inv;
    if(fabsf(z)>9.f)return Flow{0,0};
    float kernel=source*width*inv*expf(-.5f*z*z);
    // The wall collects less at the fast centre than at the two margins.
    // Project a unit-integral quadratic uptake profile through the pixel
    // kernel. The unfocused limit preserves integrated solute exactly.
    float edge=1.f+.63f*(z*z-1.f)*(1.f-fp*fp/(12.f*v));
    return Flow{kernel*expf(-.438f*drop),kernel*edge*precipitate(drop,s)};
}
M48 Flow runoff(float dx,float drop,float drift,float width,float source,float fp){
    return transport(dx,drop,drift,width,source,fp,iron());
}
// A uniformly fed finite sill, cornice, plank seam or lip. Its endpoints
// belong to the geometry, not a random lattice. Convolution of a top hat
// with the same dispersive film. Edge uptake is reserved for small jets.
M48 Flow sheetRunoff(float dx,float drop,float drift,float halfSpan,float source,float fp,
                     Solute s=iron()){
    if(drop<0.f||source<=0.f||halfSpan<=0.f)return Flow{0,0};
    float v=2.f*s.dispersion*drop+fp*fp/12.f;
    float x=fabsf(dx-drift);
    if(v==0.f){
        float q=x<halfSpan?source:(x==halfSpan?.5f*source:0.f);
        return Flow{q,q*s.preformed};
    }
    float t=1.f/sqrtf(2.f*v);
    float q=.5f*source*(erff((halfSpan-x)*t)+erff((halfSpan+x)*t));
    return Flow{q*expf(-.438f*drop),q*precipitate(drop,s)};
}
}}
