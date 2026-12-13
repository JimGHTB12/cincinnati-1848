#pragma once
#include "../photoreal_humans/nail49.cuh"
// Include after mat1848/materials.cuh. Uses its host/device primitives.
// All spatial arguments are in object-rest metres. N, q.u, q.v, V, L
// must be in the same orthonormal frame. Both directions point away.
namespace life28 {
using namespace mat1848;
using mat1848::sat; using mat1848::pow5; using mat1848::unit; using mat1848::sq; using mat1848::rgb;
M48 float bell(float a,float b){return expf(-a*a-b*b);}
M48 float3 wedge(float3 a,float3 b){
 return mat1848::rgb(a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x);
}
M48 float3 project(float3 t,float3 n){
 float3 a=add(t,scale(n,-dp(t,n)));
 if(dp(a,a)<1.e-8f)a=wedge(n,fabsf(n.y)<.87f?mat1848::rgb(0,1,0):mat1848::rgb(1,0,0));
 return mat1848::unit(a);
}
M48 Plane frame(float3 n,unsigned code,float u,float v){
 float3 a=project(mat1848::rgb(1,0,0),n);
 if(code&127){
  a=mat1848::unit(wedge(fabsf(n.y)<.995f?mat1848::rgb(0,1,0):mat1848::rgb(0,0,1),n));
  float phi=6.283185307f*((code&127)-1)/127.f;
  a=add(scale(a,cosf(phi)),scale(wedge(n,a),sinf(phi)));
 }
 return {a,scale(wedge(n,a),code&128?-1.f:1.f),u,v};
}
// k23 coordinates 4+x,y are horse bind space. 8+arc,y is poll-local.
// A whorl above the flank fans into the thigh. The growth direction
// bends around the shoulder and runs down the tendons on the cannons.
M48 float flow(float u,float y){
 if(u>7.f){
  float a=(u-8.f)/.13f;
  return -1.5708f+.5f*sinf(a)*ramp(-.39f,-.04f,y);
 }
 float x=u-4.f;
 float a=-2.91f+.69f*ramp(.38f,.82f,x)+.34f*ramp(1.48f,1.85f,y)
          +.77f*bell((x-.49f+.38f*(y-1.2f))/.21f,(y-1.19f)/.34f)
          +.94f*bell((x+.79f)/.23f,(y-1.24f)/.36f);
 float dx=x+.412f,dy=y-1.29f;
 float f=bell(dx/.146f,dy/.134f);
 a+=f*atan2f(dy*cosf(a)-dx*sinf(a),dx*cosf(a)+dy*sinf(a));
 return lerp1(-1.571f,a,ramp(.69f,1.19f,y));
}
M48 float3 skinTone(float3 dye){
 // Checker endpoints, D65. Preserve the actual pigment modulation
 // (lip, ear, eyeshadow, beard root), including tones outside the pair.
 float y=luma(dye);
 float t=mat1848::sat((y-.10097f)/.24797f);
 float3 ref=blend(mat1848::rgb(.17144f,.08438f,.05781f),mat1848::rgb(.53948f,.30499f,.22323f),t);
 return blend(dye,scale(ref,y/fmaxf(.001f,luma(ref))),.43f);
}
M48 void baseShade28(int kind,mat1848::Surface& s,Plane q,float fp,bool chart,float3& tangent,float time=60.f){
 tangent=q.u;
 if(kind==12&&chart&&q.x>19.5f&&q.x<20.5f){
  // Querry Cu70Zn30, complex n+ik averaged by module against CIE/D65.
  // Only moving bridle parts carry this chart. Dye on stationary room
  // instruments and camera brass retains the originating computation.
  float x=q.x-20.f,y=q.y;
  float burnish=grain(x,y,57.f,fp,593u);
  float pit=grain(x,y,655.f,fp,607u);
  float line=grain(x+.039f*y,y*.076f,1880.f,fp,611u);
  float scuff=grain(.49f*x+.87f*y,(.87f*x-.49f*y)*.133f,1290.f,fp,629u);
  float wear=ramp(-.33f,.32f,burnish+.48f*pit+.21f*scuff);
  float metal=.495f+.461f*wear;
  s.f0=blend(grey(.043f),mat1848::rgb(.909649659f,.778251489f,.422828570f),metal);
  s.metallic=metal;s.albedo=blend(mat1848::rgb(.069f,.041f,.018f),mat1848::rgb(.168f,.112f,.067f),wear);
  s.roughness=.456f-.228f*wear+.062f*pit+.041f*line;
  s.normal=bump(s.normal,q,.061f*line+.031f*pit+.029f*scuff,.045f*scuff-.025f*pit);
  tangent=project(q.v,s.normal);return;
 }
 if(kind==14){
  if(chart&&q.x>13.9f&&q.x<14.1f){
   s.roughness=.132f;s.f0=grey(.022f);return;
  }
  if(chart&&q.x>17.8f&&q.x<18.2f){
   nail49::coat(s,q,fp);
   return;
  }
  s.albedo=skinTone(s.albedo);
  s.roughness=.553f;s.f0=grey(.028f);
  if(!chart)return;
  bool face=q.x>11.7f&&q.x<12.3f;
  float x=q.x-(face?12.f:16.f),y=q.y;
  float oil=face?mat1848::sat(.94f*bell(x/.015f,(y+.026f)/.032f)
       +.65f*bell(x/.051f,(y-.029f)/.023f)):.39f*bell(x/.042f,(y-.076f)/.018f);
  float flush=face?bell((fabsf(x)-.042f)/.021f,(y+.025f)/.022f):oil;
  float broad=grain(x,y,93.f,fp,882u);
  float freckle=grain(x,y,452.f,fp,937u);
  Field pore=field(x*2030.f,y*1850.f,1751u);
  float micro=resolved(fp,.00052f)*(face?1.f:.644f);
  float p=micro*(pore.value-.5f);
  bool grip=q.x>15.54f&&q.x<16.46f;
  float melanin=grip?.124f*broad+.036f*freckle+.074f*p:
     .164f*broad+.118f*freckle+.182f*p-(face?.293f:.148f)*ramp(.19f,.437f,freckle);
  float blood=.103f*flush+.147f*grain(x,y,164.f,fp,4971u);
  s.albedo=clamp3(mul(s.albedo,mat1848::rgb(1+melanin+.38f*blood,1+melanin-blood,1+melanin-1.18f*blood)));
  s.roughness=.606f-.118f*oil+.104f*broad+.109f*p;
  if(grip){
   // Dry, sun-exposed dorsum. Break the pore grid with an oblique
   // second scale. Absorb into the skin instead of polishing the pits.
   float pits=grain(.81f*x+.59f*y,.81f*y-.59f*x,1370.f,fp,719u);
   float grainTone=.96f+.042f*pits+.029f*freckle;
   s.albedo=clamp3(scale(s.albedo,grainTone));
   s.f0=grey(.024f);
   s.roughness=.704f+.074f*broad+.044f*freckle+.058f*pits+.041f*p;
   s.normal=bump(s.normal,q,.042f*micro*pore.dx+.033f*freckle,.039f*micro*pore.dy+.027f*broad);
   return;
  }
  s.normal=bump(s.normal,q,.084f*micro*pore.dx+.083f*freckle,.079f*micro*pore.dy+.048f*broad);
 }else if(kind==23){
  float x=q.x,y=q.y;
  s.f0=grey(.014f);s.roughness=.736f;
  if(!chart)return;
  bool river=x>26.5f&&x<29.5f;
  if(river)x-=24.f;
  float muzzle=x>7.f?1-ramp(-.425f,-.346f,y):0.f;
  float a=flow(x,y)+.125f*grain(x,y,17.f,fp,623u);
  float c=cosf(a),b=sinf(a);
  tangent=mat1848::unit(add(scale(q.u,c),scale(q.v,b)));
  if(river&&y>.68f){
   // The local XY chart compresses at the turning flank. Project the
   // cart's actual forward/up frame onto the interpolated normal so
   // the short hairs change direction continuously across triangles.
   float3 lay=project(mat1848::rgb(.8f*c,b,-.6f*c),s.normal);
   if(dp(lay,tangent)<0.f)lay=scale(lay,-1.f);
   tangent=mat1848::unit(blend(tangent,lay,ramp(.68f,.93f,y)));
  }
  float patch=grain(x,y,27.f,fp,411u);
  float lock=grain(x,y,146.f,fp,883u);
  // Sample fixed local patches with slowly varying orientation. Rotating
  // absolute coordinates here would cause spurious high frequencies.
  float hair=0;
  if(fp<.0015f){
   float fx=x*100.f,fy=y*100.f;
   int ix=int(floorf(fx)),iy=int(floorf(fy));
   for(int i=0;i<2;i++)for(int j=0;j<2;j++){
    float u=fx-ix-i,v=fy-iy-j;
    float h=flow((ix+i)*.01f,(iy+j)*.01f);
    float r=cosf(h),t=sinf(h);
    hair+=fade5(1-fabsf(u))*fade5(1-fabsf(v))*
     grain(.19f*(r*u+t*v),-t*u+r*v,15.f,fp*100,253u+unsigned(ix+i)*79u+unsigned(iy+j));
   }
  }
  // Exposed shoulder hair lies down in the direction of motion. Coarser
  // hair on belly and pasterns scatters over a much wider lobe.
  float slick=x>7.f?.39f:ramp(.79f,1.39f,y);
  float sheen=grain(x,y,6.7f,fp,3001u);
  float wet=0.f;
  if(river&&y<.51f){
   // Final front and hind support depths from contacts.positions. A
   // low-pass stain follows the hair through the isolated paw stroke.
   float depth=(x>4.f?.271f:.246f)*ramp(-1.1f,15.71f,time);
   float wick=.047f+.026f*patch+.051f*lock+.023f*sheen;
   wet=1.f-ramp(depth+wick-.025f-fp,depth+wick+.059f+fp,y);
   s.wet=fmaxf(s.wet,wet);
  }
  if(river){
   float body=ramp(.66f,.97f,y);
   patch*=1.f-.52f*body;
   lock*=1.f-.55f*body;
  }
  s.albedo=clamp3(scale(s.albedo,(1+.199f*patch+.275f*lock+.321f*hair+.089f*sheen)*(1-.526f*wet)));
  s.roughness=fmaxf(.264f,.613f-.146f*slick+.104f*patch+.117f*lock+.053f*sheen-.24f*muzzle-.254f*wet);
  s.f0=grey(.028f+.014f*slick+.003f*muzzle-.005f*wet);
  s.normal=bump(s.normal,q,.032f*lock-.103f*b*hair,.031f*patch+.103f*c*hair);
  tangent=project(tangent,s.normal);
 }else if(kind==21||kind==22){
  bool wool=kind==21;
  s.roughness=wool?.81124f:.71832f;
  // A small undyed fraction in worn fibres, strongest in dense dark wool.
  // Keep the relative lightness of the garments under the same illuminant.
  float brightness=luma(s.albedo);
  float neutral=(wool?.194f:.094f)*(1-.62f*ramp(.09f,.44f,brightness));
  s.albedo=blend(s.albedo,grey(brightness),neutral);
  if(!chart)return;
  float pitch=wool?.00048f:.00067f;
  float u=q.x/pitch+.114f*sinf(q.y*171.f),v=q.y/(pitch*1.134f)+.102f*cosf(q.x*117.f);
  float a=resolved(fp,pitch),b=resolved(fp,1.134f*pitch);
  float twill=wool?sinf(1.5707963f*(u+v)):cosf(3.14159265f*u)*cosf(3.14159265f*v);
  float yarn=a*(1+twill)*cosf(6.28318531f*u)+b*(1-twill)*cosf(6.28318531f*v);
  float fleck=grain(q.x,q.y,324.f,fp,622u),nap=grain(q.x,q.y,1174.f,fp,128u);
  float ends=wool?.044f:.092f;
  float endwear=grain(q.x,q.y,12.8f,fp,761u)+.44f*grain(q.x,q.y,61.f,fp,81u);
  s.albedo=blend(s.albedo,grey(brightness),ramp(.069f,.408f,endwear)*(wool?.103f:.068f));
  s.albedo=clamp3(scale(s.albedo,1+.086f*endwear));
  s.albedo=clamp3(scale(s.albedo,1+ends*(yarn+fleck+nap)));
  s.normal=bump(s.normal,q,ends*(a*(1+twill)*sinf(6.28318531f*u)+nap),
                          ends*(b*(1-twill)*sinf(6.28318531f*v)+fleck));
  s.roughness=mat1848::sat(s.roughness+(wool?.09394f:.09809f)*(.68f*yarn+1.3f*fleck+.91f*nap));
  tangent=project(q.u,s.normal);
 }
}
// Reciprocal short-fibre reflection. A narrow longitudinal, wider
// azimuthal distribution follows the fibre tangent. Smith lambda and
// the half-vector density use the same stretched GGX metric.
M48 float3 baseEval28(int kind,mat1848::Surface s,float3 eye,float3 light,float3 t){
 if(kind==21||kind==22||kind==24)return fiberBrdf(kind,s,eye,light,t);
 if(kind!=23)return brdf(s,eye,light);
 float3 n=s.normal;
 float nv=mat1848::sat(dp(n,eye)),nl=mat1848::sat(dp(n,light));
 if(nl<=0||nv<=0)return grey(0);
 t=project(t,n);float3 b=wedge(n,t),h=mat1848::unit(add(eye,light));
 float nh=mat1848::sat(dp(n,h)),vh=mat1848::sat(dp(eye,h));
 float r=fmaxf(.058f,mat1848::sq(s.roughness));
 float ax=r*.584f,ay=r/.584f;
 float d=1.f/(3.14159265f*ax*ay*mat1848::sq(mat1848::sq(dp(t,h)/ax)+mat1848::sq(dp(b,h)/ay)+nh*nh));
 float gv=sqrtf(mat1848::sq(ax*dp(t,eye))+mat1848::sq(ay*dp(b,eye))+nv*nv);
 float gl=sqrtf(mat1848::sq(ax*dp(t,light))+mat1848::sq(ay*dp(b,light))+nl*nl);
 float vis=.5f/fmaxf(1.e-8f,nl*gv+nv*gl);
 float3 f=fresnel(s.f0,vh);
 float3 reflection=scale(f,d*vis);
 float silk=mat1848::pow5(1-vh)*expf(-mat1848::sq(5.f*dp(h,t)));
 float3 scatter=blend(scale(s.albedo,.967f),grey(.89f),silk);
 // Each diffuse path traverses the cuticle twice. The unattenuated
 // diffuse lobe would add energy along grazing directions on wet hair.
 float transmit=(1.f-mat1848::pow5(1.f-nv))*(1.f-mat1848::pow5(1.f-nl));
 return add(reflection,scale(scatter,.318309886f*.94f*transmit));
}
// Importance-sampled radial kernels on the tangent disk. One near layer
// (epidermis), two broader blood-rich dermal paths. Each channel's weights
// sum to one, with a shorter red path for higher pigment density.
struct Diffusion{float radius;float3 weight;};
M48 Diffusion sampleSkin(float3 color,float which,float sample){
 float tone=mat1848::sat((luma(color)-.10097f)/.24797f);
 int i=which<.48f?0:which<.8f?1:2;
 float width=i==0?.00023f:i==1?.00079f:.00195f;
 float3 w=i==0?mat1848::rgb(.27f,.54f,.73f):i==1?mat1848::rgb(.37f,.37f,.23f):mat1848::rgb(.36f,.09f,.04f);
 return {-logf(fmaxf(1.e-7f,1-sample))*width*(.78f+.22f*tone),scale(w,1.f/(i==0?.48f:i==1?.32f:.20f))};
}
}

// Organic sheen 38, composed with life 28 1ec9477f6885.
namespace organic38 {
using namespace mat1848;
// Estevez & Kulla 2017, fitted shadowing for the Charlie distribution.
// Both branches meet at 1/2. Evaluating the fit on [0,.5] avoids extrapolation.
M48 float fit(float x,float a) {
 float t=(1-a)*(1-a);
 return lerp1(21.5473f,25.3245f,t)/
   (1+lerp1(3.82987f,3.32435f,t)*powf(x,lerp1(.19823f,.16801f,t)))
   +lerp1(-1.97760f,-1.27393f,t)*x+lerp1(-4.32054f,-4.85967f,t);
}
M48 float masking(float x,float a) {
 return expf(x<.5f?fit(x,a):2*fit(.5f,a)-fit(1-x,a));
}
M48 float3 reflectPile(int k,Surface s,float3 V,float3 L,float3 T) {
 if(k!=21&&k!=22)return life28::baseEval28(k,s,V,L,T);
 float nv=mat1848::sat(dp(s.normal,V)),nl=mat1848::sat(dp(s.normal,L));
 if(nv<=0||nl<=0)return grey(0);
 float3 H=mat1848::unit(add(V,L));
 float nh=mat1848::sat(dp(s.normal,H));
 float a=fminf(.85f,fmaxf(.24f,s.roughness*s.roughness));
 float D=(2+1/a)*.159154943f*powf(fmaxf(0.f,1-nh*nh),.5f/a);
 float vis=.25f/fmaxf(1.e-10f,nv*nl*(1+masking(nv,a)+masking(nl,a)));
 // Projected warp/weft. Reflection strongest across the dominant yarn.
 // A reciprocal mixture reserves energy for the pile at BOTH endpoints.
 float warp=mat1848::sq(dp(T,H));
 float yarn=1-(k==21?.19f:.38f)*warp;
 float3 scatter=blend(s.albedo,grey(.93f),k==21?.66f:.48f);
 float weight=k==21?.236f:.146f;
 return blend(brdf(s,V,L),scale(scatter,D*vis*yarn),weight);
}
M48 void finish(int k,Surface& s,Plane q,float fp,bool chart,float3& T,float seconds) {
 life28::baseShade28(k,s,q,fp,chart,T,seconds);
 if(!chart)return;
 float x=q.x,y=q.y;
 if(k==23){
  // Whorls, lay and wetting already come from the rig's bind coordinates.
  // Tighten the longitudinal peak where the hair is burnished or clumped.
  bool river=x>26.5f&&x<29.5f;
  if(river)x-=24;
  if(x>7.f&&x<9.f){
   float film=1-ramp(-.437f,-.358f,y);
   s.roughness=lerp1(s.roughness,.218f,film);
   s.albedo=scale(s.albedo,1-.146f*film);
  }else if(x>2.5f&&x<5.5f){
   x-=4;
   float lay=life28::bell((x+.687f)/.305f,(y-1.405f)/.245f)
     +life28::bell((x-.555f+.32f*(y-1.31f))/.205f,(y-1.313f)/.316f)
     +life28::bell((x-.823f)/.273f,(y-1.672f)/.273f);
   float gloss=mat1848::sat(lay+.57f*s.wet);
   s.roughness=fmaxf(.219f,s.roughness-.095f*gloss);
   s.f0=blend(s.f0,grey(.046f),gloss*.54f);
   if(river&&y>.63f){
    float coat=ramp(.63f,.98f,y);
    s.roughness=lerp1(s.roughness,.508f-.042f*gloss,coat*.76f);
   }
   if(river&&y<.52f){
    // Narrow rising wet streaks on the pastern, before the dry hair breaks up.
    float wick=grain(x,y*.145f,128.f,fp,383u);
    float edge=(x>0?.271f:.246f)*ramp(-1.1f,15.71f,seconds);
    float wet=(1-ramp(edge+.051f-fp,edge+.129f+fp,y-.094f*wick))*ramp(0.f,.16f,edge);
    s.albedo=scale(s.albedo,1-.27f*wet*(1-s.wet));
    s.roughness=lerp1(s.roughness,.224f,wet);
    s.wet=fmaxf(wet,s.wet);
   }
  }
 }else if(k==14&&s.roughness>.37f){
  bool arm=x>21.8f&&x<22.2f,hand=x>15.8f&&x<16.2f,face=x>11.7f&&x<12.3f;
  if(!(arm||hand||face))return;
  float exposure=arm?ramp(.008f,.087f,y):hand?life28::bell((y-.078f)/.023f,0):0;
  float ear=face?ramp(.062f,.079f,fabsf(x-12))*life28::bell((y+.017f)/.027f,0):0;
  float beads=ramp(.05f,.41f,grain(x,y,327.f,fp,3809u));
  s.albedo=clamp3(mul(s.albedo,mat1848::rgb(1-.055f*exposure+.072f*ear,
                       1-.128f*exposure-.095f*ear,1-.157f*exposure-.106f*ear)));
  if(!hand)s.roughness=fmaxf(.31f,s.roughness-beads*(.077f+.062f*exposure));
 }else if(k==21||k==22){
  // Caban normal RMS x/y .048/.036, rough linen .087/.109 (decoded).
  float u=grain(x,.27f*y,1280.f,fp,3821u),v=grain(.23f*x,y,1440.f,fp,3831u);
  s.normal=bump(s.normal,q,(k==21?.048f:.087f)*u,(k==21?.036f:.109f)*v);
  T=life28::project(T,s.normal);
 }
}
}

namespace life28 {
M48 void shade(int k,mat1848::Surface& s,Plane q,float fp,bool chart,float3& T,float seconds=60.f){
 organic38::finish(k,s,q,fp,chart,T,seconds);
}
M48 float3 evaluate(int k,mat1848::Surface s,float3 V,float3 L,float3 T){
 return organic38::reflectPile(k,s,V,L,T);
}
}
