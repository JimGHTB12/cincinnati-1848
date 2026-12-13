"""Diffuse pressure returns sampled on the actual terrain used by the scene.

An incoming point source illuminates finite sloping patches. Only patches that
can see the source and the listening position contribute. Air absorption and
wind are evaluated on both legs. We group the fine returns by bearing for the
last few metres of moving-head tracking, without moving the selected facets.
"""
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy import fft, signal
from scipy.ndimage import map_coordinates
from weather import C,flight

ROOT=Path(__file__).resolve().parent/'inputs'
def norm(x):
    return np.sqrt(np.sum(x*x,axis=-1))

@lru_cache(maxsize=2)
def surface(name):
    path=ROOT/(name+'.npz')
    expected=json.loads((ROOT/'relief.json').read_text())[name]['sha256']
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        raise ValueError('Mismatched topography for '+name)
    with np.load(path) as grid:
        return tuple(grid[k] for k in ('x','y','z'))

def height(x,z):
    """Bilinear samples in the union of grids, highest resolution first."""
    x,z=np.broadcast_arrays(x,z)
    shape=x.shape
    result=np.empty(x.size,'f')
    x,z=x.ravel(),z.ravel()
    used=np.zeros(len(x),bool)
    for name in ('adams22','basin22'):
        gx,y,gz=surface(name)
        selected=~used&(x>=gx[0])&(x<=gx[-1])&(z>=gz[0])&(z<=gz[-1])
        i=(z[selected]-gz[0])/(gz[1]-gz[0])
        j=(x[selected]-gx[0])/(gx[1]-gx[0])
        result[selected]=map_coordinates(y,[i,j],order=1,mode='nearest')
        used|=selected
    result[~used]=0
    return result.reshape(shape)

@lru_cache(maxsize=1)
def facets():
    # Stratified spatial sampling. Each selected cell carries the surface
    # area it represents, so coarsening cannot change the expected energy.
    rng=np.random.default_rng(18480924)
    patches=[]
    for name,cap in [('adams22',11100),('basin22',8100)]:
        x,y,z=surface(name)
        dz,dx=np.gradient(y,z,x)
        radius=np.hypot(x[None,:],z[:,None])
        valid=(y>=35)&(radius>450)&(radius<2680)&(np.hypot(dx,dz)>.044)
        if name=='basin22':
            valid&=~(((x>=400)&(x<=1700))[None,:]&((z>=-1450)&(z<=0))[:,None])
        iz,ix=np.where(valid)
        area=(x[1]-x[0])*(z[1]-z[0])*len(ix)/min(cap,len(ix))
        sample=rng.choice(len(ix),size=min(cap,len(ix)),replace=False)
        i,j=iz[sample],ix[sample]
        upward=np.column_stack([-dx[i,j],np.ones(len(i)),-dz[i,j]])
        scale=norm(upward)
        xyz=np.column_stack([x[j],y[i,j],z[i]]).astype(float)
        patches.append(np.column_stack([xyz,upward/scale[:,None],area*scale]))
    return np.vstack(patches)

@lru_cache(maxsize=64)
def visibility(receiver):
    p=facets()[:,:3]
    eye=np.asarray(receiver)
    # A ray just touching a grazing slope can escape either side of the
    # facet. One metre tolerance covers terrain detail below grid scale.
    visible=np.ones(len(p),bool)
    for f in np.arange(1,64)/64:
        j=np.flatnonzero(visible)
        q=eye+(p[j]-eye)*f
        visible[j[q[:,1]+1.0<height(q[:,0],q[:,2])]]=False
    return visible

def scatter(source,receiver,seed=1848):
    """Lengths, incidence-weighted pressure and delays of visible terrain."""
    source,receiver=np.asarray(source,float),np.asarray(receiver,float)
    patches=facets()
    p=patches[:,:3]
    d1=norm(source-p)
    d2=norm(receiver-p)
    incoming=np.sum((source-p)*patches[:,3:6],axis=1)/np.maximum(1.,d1)
    outgoing=np.sum((receiver-p)*patches[:,3:6],axis=1)/np.maximum(1.,d2)
    active=(incoming>0)&(outgoing>0)&(d1>95)&(d2>95)
    active&=visibility(tuple(source))&visibility(tuple(receiver))
    # Lambertian area factor with a reduced diffuse coefficient for porous
    # wooded surfaces. Random sign represents unresolved subfacet phase.
    rng=np.random.default_rng(seed)
    phase=rng.choice([-1.,1.],len(p))[active]
    amplitude=phase*np.sqrt(.145*patches[active,6]*incoming[active]*outgoing[active]/np.pi)
    amplitude/=d1[active]*d2[active]
    p=p[active]
    delay=flight(source,p,d1[active])+flight(p,receiver,d2[active])
    return p,delay,amplitude,(d1+d2)[active]

def clusters(source,receiver,sr,seed,air):
    """Project exact two-leg scatter onto moving binaural image paths."""
    yield from apertures(scatter(source,receiver,seed),receiver,sr,air)

def apertures(rays,receiver,sr,air,*,cutoff=2680):
    """Preserve fractional arrivals and directional pressure in a ray bundle."""
    p,delay,amp,travel=rays
    direction=p-receiver
    sector=np.floor(np.arctan2(direction[:,2],direction[:,0])*(10/(2*np.pi))).astype(int)
    for k in np.unique(sector):
        select=sector==k
        weight=amp[select]**2
        if weight.sum()<1e-17:continue
        # The secondary source is a virtual directional aperture. Keep its
        # second leg shorter than the most direct true path in the sector.
        direction=np.average(p[select],axis=0,weights=weight)-receiver
        r=min(.72*np.min(travel[select]),norm(direction))
        if r<.01: continue
        center=receiver+direction*r/norm(direction)
        leg=flight(center,receiver,r)
        index=(delay[select]-leg)*sr
        base=int(np.floor(index.min()))-12
        frac=index-np.floor(index)
        idx=np.floor(index).astype(int)-base
        pressure=amp[select]*np.hypot(r,.75)
        # Fractional time-of-flight for each cell, then air loss on the
        # remaining distance. Soft terrain loses upper partials first.
        ir=np.bincount(idx,weights=pressure*(1-frac))
        ir=np.r_[ir,0]+np.r_[0,np.bincount(idx,weights=pressure*frac)]
        length=np.average(travel[select]-r,weights=weight)
        freq=fft.rfftfreq(len(ir),1/sr)
        loss=np.exp(-air(freq)*length*np.log(10)/20)/np.sqrt(1+(freq/cutoff)**2)
        ir=fft.irfft(fft.rfft(ir)*loss,n=len(ir)).astype('f')
        yield center,base/sr,ir
