"""Corresponding average-daylight to dim-surround SDR display values.

Retain J,C,h and allow the changing surround (c, Nc, F). The same physical
diffuse reference is used for every shot. The physical model's illuminance
is in units of the open horizontal downwelling irradiance / pi. For a white
wall facing due south rather than upward, direct illumination is proportional
to the southward solar component. Near-ground secondary and shadowing are
local observations and remain in the input ray integrals.
"""
from correspondence import RGB_TO_XYZ,ABP,RGB,BASIS,UNIT_CD,Y,bounded
import numpy as np
DNI=np.array([1.43,1.227,.971])
def viewing(white,la,f):
    norm=white@RGB_TO_XYZ[1]
    q=(5*la+1)**-4
    fl=q*la+.1*(1-q)**2*(5*la)**(1/3)
    discount=f*(1.-np.exp((-la-42.)/92.)/3.6)
    forward=fl*((1.-discount)/norm+discount/(BASIS@white))[:,None]*BASIS
    z=(forward@white)**.42
    pw=ABP[0]@(400*z/(27.13+z))
    return forward,pw,fl
def matrices(horizontal,mean,dim=True,reflectance=.82,peak_cd=125.0):
    # A white vertical Lambertian, open sun. Cosine integral over the
    # unoccluded half of the sky above a vertical surface, isotropic reference.
    # Adaptation chromaticity comes from the full hemisphere.
    w=np.array(horizontal,float)
    wall=DNI*.5455583+(w-DNI*.66366514)*.5
    white=w*(reflectance*(wall@Y)/(w@Y))
    target=np.ones(3)
    a,p,fa=viewing(white,max(1.,mean*UNIT_CD),1.)
    b,r,fb=viewing(target,.20*peak_cd,.9 if dim else 1.)
    return (a.T,np.linalg.inv(b).T,p,r,.69/(.59 if dim else .69),.9 if dim else 1.)
def daylight(rgb,pars):
    typ=rgb.dtype
    a,b,p,r,exponent,nc=pars
    t=rgb@a.astype(typ)
    f=np.abs(t)**.42
    curve=np.copysign(400*f/(27.13+f),t)
    axes=curve@ABP.T.astype(typ)
    L,u,v=np.moveaxis(axes,-1,0)
    dest=r*np.maximum(0.,L/p)**exponent
    term=(11*u+108*v)/23
    factor=(dest+.305)/np.maximum(.00001,nc*(L+.305)+(1.-nc)*term)
    u*=factor;v*=factor;L[:]=dest
    q=axes@RGB.T.astype(typ)
    mag=np.minimum(398.,np.abs(q))
    linear=np.copysign((27.13*mag/(400-mag))**(1/.42),q)
    return linear@b.astype(typ)
def display(rgb,horizontal,mean,dim=True,reflectance=.82):
    pars=matrices(horizontal,mean,dim,reflectance)
    return bounded(daylight(rgb,pars))
def project(rgb,white,mean,depth,stop=0,workers=1):
    # One adaptation state per view. Tiles share the matrices and include
    # the same observer/display conditions all the way to the image edge.
    from concurrent.futures import ThreadPoolExecutor
    from daylight import encode
    params=matrices(white,mean,dim=False,reflectance=.86)
    frame=np.empty(rgb.shape,np.uint8 if depth==8 else np.uint16)
    def tile(i):
        x=rgb[i:i+80]
        if stop:x=x*np.float32(2.**stop)
        out=encode(bounded(daylight(x,params)),depth)
        frame[i:i+80]=out
    if workers>1:
        with ThreadPoolExecutor(max_workers=min(workers,32)) as pool:
            list(pool.map(tile,range(0,len(rgb),80)))
    else:
        for i in range(0,len(rgb),80):tile(i)
    return frame
def description(white,mean):
    w=np.asarray(white,'d')
    wall=DNI*.5455583+(w-DNI*.66366514)*.5
    return dict(illuminant='zenith_cosine_plus_direct',screen_response='CIECAM16_JCh',matte_reflectance=.86,
                source_white_cd_m2=float(.86*(wall@Y)*UNIT_CD),adapting_cd_m2=max(1.,mean*UNIT_CD),
                screen_white_cd_m2=125.,screen_surround='average',shoulder=.64,transfer='iec61966-2-1')
