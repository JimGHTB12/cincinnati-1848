RT_DEVICE float noise(V p){return tex3D<float>(sc.noise,p.x/128,p.y/128,p.z/128);}
RT_DEVICE float fb(V p){return noise(p)*.53+noise(p*2.17f+12)*.266+noise(p*4.69f+37)*.133+noise(p*9.61f)*.071;}
RT_DEVICE float fract(float x){return x-floorf(x);}
RT_DEVICE float cell(float a,float b){return rnd(U(int(floorf(a)))*123127u+U(int(floorf(b)))*113u);}
RT_DEVICE V rgb(U c){V r=V(c>>16,(c>>8)&255,c&255)/255;return r*r*(r*.305306f+.682171f)+r*.01252f;}
struct BuiltinSurface{V color,n;float rough,spec;};
RT_DEVICE BuiltinSurface material(V p,V n,U key,U k,float pix){
 V c=rgb(key);float rough=.73,spec=.033;
 V q=p+V(425,627,30);
 V u=fabs(n.z)>.77?X:unit(cross(Z,n)),v=cross(n,u);
 float x=dot(u,q),y=dot(v,q);
 float grime=fb(p*V(.52,.52,.235)),patch=fb(p*4.9),fine=noise(p*73);
 float scale=1-S(.014,.16,pix);
 float a=0,b=0;
 if(k==BRICK||k==STONE||k==SHINGLE||k==PLANK||k==SLATE||k==GROUND){
 float w=.218,h=.074;
 if(k==STONE){w=.69;h=.289;}
 if(k==SHINGLE||k==SLATE){w=.24;h=.165;}
 if(k==PLANK){w=4.4;h=.168;}
 if(k==GROUND){w=.213;h=.128;x+=.09*noise(q*1.3);y+=.041*noise(q*2.4);}
 float z=(y+.003*(fine-.5))/h;
 float l=(x+.008*(noise(q*34)-.5))/w+(int(floorf(z))&1)*.5+.056*floorf(z);
 float brick=cell(l,z);
 float fx=fract(l),fy=fract(z),dx=fminf(fx,1-fx)*w,dy=fminf(fy,1-fy)*h;
 float gap=(k==PLANK?.002:k==BRICK?.005:.008)*(.64+.76*fine);
 float r=S(gap*.36,gap*1.34,fminf(dx,dy));
 c*=.72+.5*brick;
 if(k==BRICK)c*=V(1,.92+cell(l+35,z)*.14,.87+cell(l-3,z)*.25);
 V mortar=k==BRICK?V(.277,.215,.163):c*.34;
 c=mix(mortar,c,r);a=(fx>.5?1:-1)*S(gap*2,0,dx)*.49;b=(fy>.5?1:-1)*S(gap*2,0,dy)*.57;
 if(k==SLATE||k==SHINGLE)b+=.06*brick-.077;
 if(k==GROUND){
 float rut=fb(V(p.x*.46,p.y*.064,p.x*.43+p.y*.12));
 float dust=S(.25,.68,rut+.16*(patch-.5));c=mix(c,V(.267,.196,.127)*(.55+.65*grime),dust);
 a*=1-dust;b*=1-dust;
 if(p.z<1)c*=.39+.61*S(.12,.83,p.z+patch*.29);
 }
 rough=k==SLATE?.4:.79;
 } else if(k==IRON||k==BRASS){
 rough=k==IRON?.48:.26;spec=k==IRON?.09:.45;
 float rust=S(.55,.82,patch+.3*(grime-.5));if(k==IRON)c=mix(c,V(.116,.042,.019),rust*.68);
 c*=.59+.71*grime;
 }else if(k==PAINT||k==TIMBER||k==ROPE){
 float g=fb(V(1.4*x,80*y+2*noise(p*3),2*q.z));
 float loss=S(.58,.78,.49*grime+.26*patch+.25*g+.13*(fine-.5));
 if(k==PAINT){c=mix(c,V(.122,.078,.048),loss*.82);rough=.48;c*=.72+.46*grime;}
 else {c*=.39+1.1*g;b+=.28*(g-.5);}
 }else if(k==GLASS){spec=.34;rough=.063;c*=.33;a=(noise(p*3)-.5)*.042;b=(patch-.5)*.069;}
 else if(k==LEAF){spec=.016;rough=.42;}
 else if(k==CLOTH){spec=.019;rough=.94;}
 else if(k==PLASTER){c*=.65+.56*grime;}
 c*=.61+.45*patch+.31*grime+(fine-.5)*.225;
 float micro=k==GLASS?.002:(k==GROUND||k==DIRT?.42:.138);
 a+=micro*(fine-.5);b+=micro*(noise(q*63)-.5);
 n=unit(n+(u*a+v*b)*(.42+.58*scale));
 return {c,n,rough,spec};
}
