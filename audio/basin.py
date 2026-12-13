"""Secondary diffuse outdoor energy, in world space, for the A13 pressure bus.

A cloud of patches on banks, water, buildings and hills launches scattered
pressure into finite solid angles. Retain the extra travel of a scattering
encounter after each primary bounce. Direct and first-order returns stay in
the existing scene. T60 describes local energy loss after mixing, not a
deadline for distant geometric echoes or a surveyed historic room constant.
"""
import hashlib, json
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy import fft,signal
from scipy.ndimage import gaussian_filter,map_coordinates
import space as sp

SR=sp.SR
DATA=sp.HERE/'inputs'
RT=3.85
SECTORS=6
MIX=.115
NORM=np.linalg.norm


@lru_cache(maxsize=1)
def patches():
    # Same pixel-centre registration as module. Ignore modern inundation,
    # fill and river levees below 37 m above the September low-water datum.
    path=DATA/'usgs_3dep_elev_m.npy'
    if hashlib.sha256(path.read_bytes()).hexdigest()!='d851184e717195e5508a569e0d16b7102f346701d60009930cf68ab523731ed1':
        raise ValueError('3DEP registration changed')
    lo,bot,hi,top=json.loads((DATA/'dem_metadata.json').read_text())['bbox_wgs84']
    dem=gaussian_filter(np.load(path).astype(float),.7)-134
    nz,nx=dem.shape
    x=290+(lo+(np.arange(nx)+.5)*(hi-lo)/nx+84.505)*86400
    z=510+(39.095-top+(np.arange(nz)+.5)*(top-bot)/nz)*111020
    dz,dx=np.gradient(dem,z,x)
    iz,ix=np.where((dem>37)&(np.hypot(dx,dz)>.06))
    # Thin with a fixed seed, increasing each patch's area proportionally.
    rng=np.random.default_rng(184847)
    choose=rng.choice(len(ix),min(len(ix),11000),replace=False)
    area=(x[1]-x[0])*(z[1]-z[0])*len(ix)/len(choose)
    i,j=iz[choose],ix[choose]
    normal=np.c_[-dx[i,j],np.ones(len(i)),-dz[i,j]]
    size=NORM(normal,axis=1)
    hills=np.c_[x[j],dem[i,j],z[i],normal/size[:,None],area*size*.28]
    # Water roughness contributes only a small diffuse component. Do not
    # synthesize the grazing pressure image already in the score.
    u,v=np.meshgrid(np.arange(-960,1120,13.),np.arange(7,643,12.))
    valid=v<432-.233*(u-290)
    u,v=u[valid],v[valid]
    water=np.c_[u,0*u,v,0*u,1+0*u,0*u,.036*13*12+0*u]
    walls=sp.district.facades()[::5].copy()
    walls[:,6]*=5*.31
    return np.vstack([hills,water,walls]),len(hills),len(water),x,z,dem


@lru_cache(maxsize=64)
def illumination(endpoint):
    a,nh,nw,x,z,y=patches()
    p=a[:,:3]
    vector=endpoint-p
    d=NORM(vector,axis=1)
    mu=(vector*a[:,3:6]).sum(1)/np.maximum(d,1.)
    visible=(mu>0)&(d>9)
    # Hillside self-shadow. Buildings are an unresolved, porous canopy on
    # these multi-scatter paths. First-order screens remain in #13.
    for fraction in np.linspace(.04,.985,32):
        k=np.flatnonzero(visible[:nh])
        q=p[k]+vector[k]*fraction
        h=map_coordinates(y,[(q[:,2]-z[0])/(z[1]-z[0]),(q[:,0]-x[0])/(x[1]-x[0])],order=1)
        visible[k[(h>37)&(h>q[:,1]+1.5)]]=False
    return np.where(visible,mu,0),d


def radiance(src,eye):
    a,nh,nw,*_=patches()
    inc,d1=illumination(tuple(src))
    out,d2=illumination(tuple(eye))
    # Retain geometric returns to twice the requested local decay time.
    # Long primary hillside echoes are carried separately by sp.hill.
    direct=NORM(src-eye)
    valid=(inc*out>0)&(d1+d2<direct+sp.C*7.7)
    index=np.flatnonzero(valid)
    p=a[index,:3]
    travel=(d1+d2)[index]
    delay=sp.flight(src,p,d1[index])+sp.flight(p,eye,d2[index])
    # Solid-angle coupling. Prevent unbounded energy at a nearby large wall.
    energy=np.minimum(.2,a[index,6]*inc[index]/(np.pi*d1[index]**2))*out[index]/d2[index]**2
    # Escape from the open valley attenuates *diffuse* energy along
    # excess travel. Air relaxation is a separate frequency-dependent loss.
    extra=np.maximum(0.,delay-sp.flight(src,eye,direct))
    energy*=np.exp(-2*np.log(1000)*extra/RT)
    sector=np.floor(np.arctan2(p[:,2]-eye[2],p[:,0]-eye[0])*SECTORS/(2*np.pi)).astype(int)
    kind=np.where(index<nh,0,np.where(index<nh+nw,1,2))
    return p,travel,delay,energy,sector,kind


def diffuse(rng,rt=RT):
    """Unit energy stochastic secondary paths, increasing density with time."""
    samples=round(4.5*SR)
    t=np.arange(samples)/SR
    density=.077+.38*sp.ramp(t/.88)
    mask=rng.random(samples)<density
    y=mask*rng.choice([-1.,1.],samples)/np.sqrt(density)
    y*=sp.ramp(t/.052)*np.exp(-np.log(1000)*t/rt)*sp.ramp((4.5-t)/.18)
    y/=NORM(y)
    # Equal impulse density is not equivalent to equal air path. Filter
    # successive time slabs with the air loss at their own travel distance.
    for i in range(0,len(y),SR//8):
        s=y[i:i+SR//8]
        s[:]=air_filter(s,(i+.5*len(s))/SR*sp.C)
    return y


def air_filter(x,distance):
    # Reflect the ends to avoid cyclic wrap of a strong tap into the onset.
    n=fft.next_fast_len(len(x)+512)
    f=fft.rfftfreq(n,1/SR)
    spectrum=fft.rfft(x,n=n)
    spectrum*=np.exp(-sp.air(f)*distance*(np.log(10)/20))
    return fft.irfft(spectrum,n=n)[:len(x)]


def apertures(src,eye,seed):
    p,travel,delay,energy,sector,kind=radiance(src,eye)
    rng=np.random.default_rng(seed)
    for k in np.unique(sector):
        select=sector==k
        weights=energy[select]
        if weights.sum()<1e-15: continue
        vec=np.average(p[select]-eye,axis=0,weights=weights)
        radius=min(.68*travel[select].min(),NORM(vec))
        if radius<.1:continue
        center=eye+vec*(radius/NORM(vec))
        remaining=sp.flight(center,eye,radius)
        # Extra path length before a patch radiates diffuse pressure. This
        # leaves finite-panel/specular and primary DEM arrivals untouched.
        pos=(delay[select]+MIX-remaining)*SR
        base=int(np.floor(pos.min()))-128
        pos-=base
        ir=np.zeros(int(pos.max())+256)
        rel=travel[select]-radius+MIX*sp.C
        coeff=np.sqrt(weights)*rng.choice([-1.,1.],len(weights))*np.hypot(radius,.75)
        # Secondary encounter survival amplitude. Sparse forest and water
        # scatter less back toward the river than the street canyons.
        coeff*=np.array([.39,.24,.43])[kind[select]]
        bins=(rel//240).astype(int)
        for group in np.unique(bins):
            ids=bins==group
            where=pos[ids]
            low=np.floor(where).astype(int)
            frac=where-low
            taps=np.zeros(low.max()+130)
            np.add.at(taps,low,coeff[ids]*(1-frac))
            np.add.at(taps,low+1,coeff[ids]*frac)
            ir[:len(taps)]+=air_filter(taps,np.average(rel[ids],weights=weights[ids]))
        kernel=signal.oaconvolve(ir,diffuse(rng)).astype('f')
        yield center,base/SR,kernel


def returns(x,time,p,cam):
    # Freeze the incident field of a slow stack at its acoustic centre.
    # The receiver orientation and outgoing leg remain fully time-varying.
    src=sp.at(p,np.array([time+.5*len(x)/SR]))[0].astype(float)
    result=np.zeros((sp.N,2),'f')
    seed=int.from_bytes(hashlib.sha256(np.round(src,4).tobytes()).digest()[:4],'little')
    for shot,(a,b,curve) in cam.takes.items():
        if time>b+.28 or time+len(x)/SR+18<a-.28:continue
        eye=curve(.5*(a+b))[:3]
        direct=NORM(src-eye)/sp.C
        if time+direct+MIX>b+.36:continue
        for center,delay,ir in apertures(src,eye,seed+shot):
            leg=NORM(center-eye)/sp.C
            if time+delay+leg>b+.46 or time+delay+leg+(len(ir)+len(x))/SR<a-.46:continue
            last=round((b+.5-time-delay-leg)*SR)
            if last<=0:continue
            tail=signal.oaconvolve(x[:last],ir[:last])[:last].astype('f')
            sp.binaural(tail,time+delay,center,cam,('direct',),only=a,edit=.28,screen=False,into=result)
    return result


def active(label,stem):
    return (stem=='bronze' or (stem=='steam' and label.startswith('underway')) or
            (stem=='life' and ('call' in label.lower() or 'distant conversation' in label.lower())))
