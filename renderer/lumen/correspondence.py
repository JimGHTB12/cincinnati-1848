"""Scene / display corresponding colours for an average surround.

A compact analytic CIECAM16 inversion. Both viewing conditions use
n=0.20 and average surround, so Nbb, z and the exponent in J cancel.
All inputs and outputs are linear D65 Rec.709 (floating point).
CIE 248:2022, DOI 10.25039/TR.248.2022. Colourfulness and chroma
matches are separate experiments, no spatial correction or hue grading.
"""
import numpy as np
RGB_TO_XYZ=np.array([[.4124564,.3575761,.1804375],[.2126729,.7151522,.072175],[.0193339,.119192,.9503041]])
CAT16=np.array([[.401288,.650173,-.051461],[-.250268,1.204414,.045854],[-.002079,.048952,.953127]])
BASIS=CAT16@RGB_TO_XYZ
ABP=np.array([[2,1,.05],[1,-12/11,1/11],[1/9,1/9,-2/9]])
RGB=np.linalg.inv(ABP)
Y=RGB_TO_XYZ[1].astype(np.float32)
UNIT_CD=24779.
def conditions(white,la,discount=False):
    w=np.asarray(white,'d')
    lum=w@RGB_TO_XYZ[1]
    k=1./(5*la+1)
    fl=.2*k**4*5*la+.1*(1-k**4)**2*(5*la)**(1/3)
    d=1. if discount else np.clip(1.-np.exp((-la-42.)/92.)/3.6,0,1)
    # Scale equal-energy stimuli to white Y=1 before nonlinear compression.
    forward=fl*((1.-d)/lum+d/(BASIS@w))[:,None]*BASIS
    z=(forward@w)**.42
    pw=ABP[0]@(400*z/(27.13+z))
    return forward,pw,fl
def config(white,la,display=20.,match='JCh',target=(1.,1.,1.),discount=False):
    ms,p,fs=conditions(white,la,discount)
    md,q,fd=conditions(target,display,discount)
    if match not in ('JCh','JMh'):raise ValueError(match)
    # C proportional to t^.9 sqrt(J) and M=C*FL^.25. h remains fixed.
    t_ratio=1. if match=='JCh' else (fs/fd)**(1./3.6)
    return ms.T,np.linalg.inv(md).T,q/p,1./t_ratio
def convert(linear,parameters):
    src,dst,ratio,inv=parameters
    cast=linear.dtype
    x=linear@src.astype(cast)
    z=np.abs(x)**.42
    responses=np.copysign(400*z/(27.13+z),x)
    ab=responses@ABP.T.astype(cast)
    p,a,b=np.moveaxis(ab,-1,0)
    hterm=(11*a+108*b)/23
    # Written without the usual polar coordinates. This also has a safe
    # neutral-axis limit and preserves the exact zero at true black.
    s=(p*ratio+.305)/np.maximum(1.e-5,(p+.305)*inv+hterm*(1-inv))
    a*=s;b*=s;p*=ratio
    m=ab@RGB.T.astype(cast)
    abs_m=np.minimum(398.,np.abs(m))
    raw=np.copysign((27.13*abs_m/(400-abs_m))**(1/.42),m)
    return raw@dst.astype(cast)
def bounded(linear,onset=.64):
    """C1 highlight roll-off at the physical limit, fixed chromaticity
    until the first channel clips. Preserve Y as the gamut contracts."""
    y=np.maximum(0.,linear@Y)
    t=np.maximum(0.,y-onset)/(1-onset)
    out=np.minimum(onset,y)+(1-onset)*(t/(1+t))
    rgb=linear*(out/np.maximum(y,1.e-12))[...,None]
    u=(1-out)/np.maximum(1.e-12,rgb.max(-1)-out)
    l=out/np.maximum(1.e-12,out-rgb.min(-1))
    return np.clip(out[...,None]+(rgb-out[...,None])*np.minimum(1.,np.minimum(u,l))[...,None],0.,1.)
def measure(scene_white,mean,match):
    la=max(1.,float(mean)*UNIT_CD)
    return config(scene_white,la,match=match)
def self_test():
    def forward(x,white,la):
        a,pw,f=conditions(white,la)
        t=x@a.T;z=np.abs(t)**.42
        comp=np.copysign(400*z/(27.13+z),t)+.1
        r,g,b=comp.T
        P=2*r+g+.05*b-.305
        J=100*np.maximum(P/pw,0)**(.69*(1.48+.2**.5))
        u,v=r-12*g/11+b/11,(r+g-2*b)/9
        h=np.arctan2(v,u)
        ecc=.25*(np.cos(h+2)+3.8)
        t=(50000/13)*(.725*(1/.2)**.2)*ecc*np.hypot(u,v)/(r+g+21*b/20)
        c=t**.9*np.sqrt(J/100)*(1.64-.29**.2)**.73
        return J,c,c*f**.25,h
    x=np.random.default_rng(1848).uniform(.00005,1,(24000,3))**2
    w=np.array([1.10047,1.00596,.9191])
    for dtype in (np.float64,np.float32):
        y=convert(x.astype(dtype),config(w,50.,50.,target=w))
        err=abs(y-x).max()
        print(dtype,'identity error',err)
        assert err<(1.e-11 if dtype==np.float64 else 2.e-5)
    for which,what in [(1,'JCh'),(2,'JMh')]:
        ref=forward(x,w,1450.)
        y=convert(x,config(w,1450.,20.,what))
        test=forward(y,[1.,1.,1.],20.)
        err=[float(np.max(np.abs(ref[i]-test[i]))) for i in [0,which,3]]
        print(what,'appearance error',err)
        assert max(err)<1.e-7
        assert np.isfinite(bounded(y)).all()
if __name__=='__main__':self_test()
