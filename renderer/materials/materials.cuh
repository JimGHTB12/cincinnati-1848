#pragma once
#include "masonry_1848.cuh"
#include "weathering.cuh"
#include "levee_cobbles.cuh"
#include "crown_glass.cuh"
#include "patina48.cuh"
namespace mat1848 {
M48 Surface uncoated(int kind,float3 P,float3 N,float3 V,float3 base,float footprint,unsigned seed=0u){
    float fp=fmaxf(0.f,footprint);
    Plane p=plane(P,N);
    bool row=P.x>=9.85f&&P.x<=149.15f;
    bool front=row&&P.z>=-77.3f&&P.z<=-75.35f;
    bool contact=P.x>14.79f&&P.x<132.73f&&P.z>-77.58f&&P.z<-74.56f;
    bool ground=front&&P.y<17.98f;
    bool cassilly=row&&P.z>=-114.f&&P.z<=-75.6f;
    bool embassy=P.x>=15.f&&P.x<=71.f&&P.z>3.f&&P.z<21.f;
    bool vessel=P.z>0.f&&P.z<40.f;
    bool camera=P.y>19.f&&P.y<21.f&&P.x>290.f&&P.x<292.f&&P.z>509.f&&P.z<512.f;
    if(kind==1||kind==33||kind==34){
        float north=fmaxf(-P.z,0.f);
        float grade=P.y-.15f*fminf(north,76.f)-.065f*fminf(fmaxf(north-76.f,0.f),64.f)-.03f*fmaxf(north-140.f,0.f);
        float smoke=.19f+.17f*sat(.5f-.54f*N.z-.047f*N.x);
        if(kind!=1&&!(front&&fabsf(N.z)>.71f))
            return firedFace(p,N,base,fp,seed,kind-32);
        if(front&&fabsf(N.z)>.71f){
            p.x=P.x;p.y=P.y;p.u=rgb(1,0,0);p.v=rgb(0,1,0);
            return rowClay(p,N,base,fp,seed,smoke,kind==1?0:kind-32);
        }
        return masonry(p,N,base,fp,seed,cassilly?1:int(seed&1u),grade,0.f,-1.f,smoke);
    }
    bool rotor=embassy&&fabsf(fabsf(P.z-12.f)-5.88f)<1.24f&&
               sq(P.x-29.5f)+sq(P.y-3.76f)<16.65f&&P.y<1.815f;
    if(kind==36)return standingWood(P,N,base,fp,seed);
    if(kind==19&&P.z< -4.f&&P.y>1.4f&&N.y>.89f){
        int id=findCask(P,true);
        if(id>=0)return caskInk(id,P,N,base,fp,seed);
    }
    if(kind==3||kind==4||kind==18){
        if(kind==3&&P.z< -4.f&&N.y>.89f){
            int id=findCask(P,true);
            if(id>=0)return caskHead(id,P,N,base,fp,seed);
        }
        bool deck=embassy&&P.x>=38.66f&&P.x<=62.64f&&P.z>=14.14f&&P.z<=17.58f&&
                  P.y>=7.59f&&P.y<=7.65f;
        if(deck&&kind==3&&N.y>.63f)return deckOak(p,N,base,fp,seed);
        if(kind==4&&northBoards(P,N)){
            if(northGable(P,N)||clapFront(P)){
                P=boardRest(P);
                p=plane(P,N);
            }
            Plane plank=northGable(P,N)||fabsf(N.y)>.045f?p:upright(p);
            Surface primer=timber(plank,N,base,fp,seed,kind,true,true);
            return streetCoat(primer,p,P,N,fp,seed);
        }
        bool sign=front&&kind==4&&fabsf(N.z)>.68f&&P.y>14.35f&&
                  (fabsf(P.z+75.68f)<.094f||(P.y<17.97f&&fabsf(P.z+76.53f)<.08f));
        bool broadside=embassy&&fabsf(N.z)>.68f;
        bool box=broadside&&P.x>=25.24f&&P.x<=40.62f&&P.y>=1.81f&&P.y<=4.89f
                 &&(fabsf(P.z-19.35f)<.086f||fabsf(P.z-4.65f)<.086f);
        bool fan=broadside&&P.y>=4.89f&&sq((P.x-29.5f)/4.225f)+sq((P.y-4.89f)/3.39f)<1.021f
                 &&(fabsf(P.z-19.33f)<.066f||fabsf(P.z-16.49f)<.056f||
                    fabsf(P.z-4.67f)<.066f||fabsf(P.z-7.51f)<.056f);
        bool awningPost=row&&P.y>11.3f&&P.y<18.09f&&P.z>=-75.35f&&P.z<=-71.90f;
        bool vertical=(front||awningPost)&&!sign&&fabsf(N.y)<.25f;
        Plane wall=p;
        if(vertical)p=upright(p);
        if(fan)p=fanPlank(P,seed);
        if(rotor&&kind==4)p=wheelSpoke(P,N);
        if(rotor&&kind==3){
            Plane section=floatSection(P);
            float dist=fabsf(fabsf(P.z-12.f)-5.88f);
            if(fabsf(N.z)>.75f&&fabsf(dist-1.1375f)<.019f&&section.x>3.47f)
                return crossCut(section,N,base,fp,seed);
            p=floatPlank(section,P,N);
        }
        // A paddle box cover is laid athwartships.
        if(embassy&&P.y>4.4f&&P.y<9.f&&P.z>15.48f&&P.x>25.f&&P.x<34.f&&fabsf(N.y)>.707107f)
            p=upright(p);
        Surface s=timber(p,N,base,fp,seed,kind,embassy||P.z<0.f,
                         front||awningPost||fan||box||embassy);
        if(camera)return s; // the director supplies local grain and meniscus
        if(kind==4){
            if(rotor)return rotorPaint(s,p,fp,seed);
            if(sign)return signPaint(s,p,fp,seed);
            if(vessel||front||awningPost)s=leadWear(s,p,wall,fp,seed,vessel,embassy,box);
            // leadWear already exposes the upright log residual.
            if(vertical&&ground)s.roughness=sat(s.roughness+.034f);
        }else{
            int wood=rotor?9:vertical?8:2;
            s=figuredWood(s,p,fp,seed,kind==3?(rotor?.81f:1.f):.83f,wood);
            if(ground&&!contact)s.albedo=scale(s.albedo,1.f-.37f*ramp(12.48f,11.41f,P.y));
        }
        // The live river applies ohio::wetWood after shade(). Use the
        // waterBand helper explicitly only in a stand-alone dry run.
        return s;
    }
    if(kind==5||kind==12){
        float z0=P.z>12.f?14.56f:9.44f;
        if(kind==5&&P.y>=3.81f&&P.y<=20.06f&&sq(P.x-54.4f)+sq(P.z-z0)<.45f)
            return stackIron(P,N,base,fp,seed+(P.z>12.f?981u:0u),z0);
        bool roof=P.y>18.f&&P.z< -50.f;
        Surface s=metal(p,N,base,fp,seed,kind==12,false,embassy||roof||camera);
        if(kind==5&&!camera){
            bool frame=rotor||(P.y<3.72f&&fabsf(fabsf(P.z-17.88f)-.91f)<.16f&&
                       sq(P.x-29.5f)+sq(P.y-3.76f)<16.65f&&sq(P.x-29.5f)+sq(P.y-3.76f)>5.66f);
            Wear w=scanWear(frame?10:3,p.x,p.y,fp,seed);
            if(frame)s=wheelIron(s,p,P,w,fp,seed);
            else s=substrate(s,p,w,roof?.68f:.86f);
        }
        return s;
    }
    if(kind==7||kind==20)return roofFace(P,N,base,fp,seed,kind==20);
    if(kind==15)return hemp(p,N,base,fp,seed);
    if(kind==10){
        if(P.x>=40.8f&&P.x<=45.6f&&P.y>=1.7f&&P.y<=3.65f&&P.z>=15.35f&&P.z<=16.95f)
            return bale(p,N,base,fp,seed);
        if(embassy&&P.y>7.59f&&P.y<8.37f)
            return freight(p,P,N,base,fp,seed,.5f);
        if(row&&P.y>14.12f&&P.y<18.32f&&P.z>=-76.1f&&P.z<=-71.95f)
            return awning(p,N,base,fp,seed);
        bool lowBank=P.x>=55.5f&&P.x<=56.85f&&P.z>=-5.5f&&P.z<=-4.6f;
        if(lowBank||(P.x>=-266.f&&P.x<=170.f&&P.z>=-120.f&&P.z<=-16.f)){
            float grade=P.z>=-76.f?-.15f*P.z:11.4f+.065f*(-P.z-76.f);
            float above=P.y-grade;
            if(above>=-.1f&&above<=2.f)return freight(p,P,N,base,fp,seed,above);
        }
        return sailcloth48(P,N,V,base,fp,seed,camera);
    }
    if(kind==16&&P.z< -50.f&&P.y>9.f){
        Surface s=plain(N,base);
        float plaster=grain(p.x,p.y,1.97f,fp,seed+99u);
        s.albedo=clamp3(scale(s.albedo,1.f+.19f*plaster));
        // A skim coat follows the broad substrate. Bound the gouges
        // from the rough plaster study and differentiate the same map.
        Wear skim=scanWear(18,p.x,p.y,fp,seed);
        float z=.0016f/(.0016f+fabsf(skim.h));
        skim.h*=z; skim.dx*=z*z; skim.dy*=z*z;
        skim.unresolved*=sq(z*z);
        return substrate(s,p,skim,.435f);
    }
    if(kind==6){
        if(front&&P.y>=15.68f&&fabsf(N.z)>.71f)return sash(p,N,V,base,fp,seed);
        return glass(p,N,V,base,fp,seed,cassilly||(seed&2u)==0u);
    }
    if(kind==21||kind==22||kind==23||kind==24||kind==25)return costume(kind,P,N,base,fp,seed);
    if(kind==31||kind==32)return wetSilt(p,N,base,fp,seed,kind==32);
    if(kind==2&&P.y>4.f&&P.z< -48.f)
        return ashlar(p,N,base,fp,seed);
    if(kind==8||kind==19||kind==2)return levee(p,N,base,fp,seed,P.y,0.f,kind==19,true,kind==8);
    return plain(N,base);
}
// A single soil pass at each primary or secondary intersection. Share
// the instruction stream across stone, wood and brick contact materials.
M48 Surface shade(int kind,float3 P,float3 N,float3 V,float3 base,float footprint,unsigned seed=0u){
    Surface s=uncoated(kind,P,N,V,base,footprint,seed);
    float fp=fmaxf(0.f,footprint);
    bool stone=kind==2||kind==16;
    bool clay=kind==1||kind==33||kind==34;
    bool timberFace=kind==3||kind==4||kind==18;
    if(kind==8||kind==19||kind==31)return tread48(s,P,N,fp,seed);
    if(kind==7||kind==20)return runoff48(s,P,N,fp,kind,seed);
    if(kind==5&&P.x>540.f&&P.x<581.f&&P.z>348.f&&P.z<389.f&&P.y<.71f){
        float grit=grain(P.x+P.z*.43f,P.y,57.4f,fp,84008u);
        float mud=ramp(.65f,.044f,P.y-.21f*grit)*ramp(-.22f,.193f,grit);
        s.albedo=scale(blend(s.albedo,rgb(.073f,.045f,.029f),mud),1.f-.197f*mud);
        s.metallic*=1.f-mud;s.roughness=lerp1(s.roughness,.432f,mud);return s;
    }
    if(!stone&&!clay&&!timberFace)return s;
    bool protectedRow=P.x>9.f&&P.x<150.f&&P.z> -77.58f&&P.z< -71.91f;
    bool camera=P.y>19.f&&P.y<21.f&&P.x>290.f&&P.x<292.f&&P.z>509.f&&P.z<512.f;
    if(camera|| (timberFace&&P.z>0.f&&P.z<40.f))return s;
    // The measured clapboards already received paint failure, splash,
    // soot and lap drainage in streetCoat. A second generic wall wash
    // would reconnect its individual courses into floor-height streaks.
    if(kind==4&&northBoards(P,N)&&(northGable(P,N)||(clapFront(P)&&fabsf(N.y)>.045f)))return s;
    if(!protectedRow){
        if(timberFace)s=boards48(s,P,N,plane(P,N),fp,kind,seed);
        if(kind==2&&N.y>.8f)return tread48(s,P,N,fp,seed);
        return runoff48(s,P,N,fp,kind,seed);
    }
    if(P.x>14.79f&&P.x<132.73f&&P.z>=-77.58f&&P.z<=-74.56f&&P.y>9.f){
        float porosity=kind==34?.56f:stone?.51f:.45f;
        float exposure=kind==34?1.13f:stone?1.08f:1.f;
        if(timberFace){
            exposure=.81f*ramp(13.85f,13.19f,P.y);
            if(exposure<=0.f)return s;
        }
        // Direct paving exposure changes with depth, block height and
        // slope. Mud cannot draw up a wood door as high as a porous pier.
        float ledge=ramp(.316f,1.09f,P.z+76.f)*ramp(12.21f,11.73f,P.y);
        float up=ramp(.52f,.84f,N.y)*ramp(12.21f,11.73f,P.y);
        float onStep=fmaxf(ledge,up);
        float pool=grain(P.x,P.z,.83f,fp,18480701u)+.54f*grain(P.x,P.z,3.1f,fp,18480731u)
                   +.29f*grain(P.x,P.z,17.7f,fp,18480714u);
        float pockets=ramp(-.21f,.44f,pool+.23f*ramp(.0003f,-.0017f,s.height));
        float amount=lerp1(1.f,.044f+.38f*pockets,onStep);
        return rowSoil(s,P.x,P.y,fp,porosity,exposure*amount,timberFace);
    }
    return s;
}
}
