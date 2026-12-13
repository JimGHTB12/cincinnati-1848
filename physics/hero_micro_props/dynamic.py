"""Detail variant only. World-space round cubic B-splines for OptiX."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import os
import numpy as np

here=Path(__file__).resolve().parent
P=ct.c_void_p

def spline(data):
    """Three continuous spans. Two ghost controls pin the physical ends."""
    assert str(data['basis'])=='linear'
    p=data['points'].reshape(-1,4,3)
    r=data['radii'].reshape(-1,4)
    n=len(p)
    q=np.empty((n,6,3),'f');q[:,1:5]=p
    q[:,0]=p[:,0]+(p[:,0]-p[:,1])
    q[:,5]=p[:,3]+(p[:,3]-p[:,2])
    w=np.empty((n,6),'f');w[:,1:5]=r
    w[:,0]=2*r[:,0]-r[:,1]
    w[:,5]=np.maximum(.11*r[:,0],2*r[:,3]-r[:,2])
    # Tell the shader that the leading control is beyond the root.
    # Its interpolated axial distance is zero exactly at the attachment.
    distance=np.linalg.norm(np.diff(p,axis=1),axis=2)
    axial=np.empty((n,6),'f')
    axial[:,0]=-distance[:,0];axial[:,1]=0
    axial[:,2:5]=np.cumsum(distance,axis=1)
    axial[:,5]=axial[:,4]+distance[:,2]
    starts=(np.arange(n,dtype='i')[:,None]*6+np.arange(3,dtype='i')).ravel()
    return dict(points=q.reshape(-1,3),radii=w.ravel(),axial=axial.ravel(),
                starts=starts,basis=np.array('cubic'),colors=data['colors'],kinds=data['kinds'])

@lru_cache(maxsize=1)
def resources():
    lib=ct.CDLL(str(here/'props.so'))
    lib.castCurves.argtypes=[P,ct.c_double,P,P,P];lib.castCurves.restype=ct.c_int
    lib.painterCurves.argtypes=[ct.c_float,ct.c_int,P,P];lib.painterCurves.restype=None
    frozen=here.parent/'living_city/city_5f076d7f5961.so'
    local=here/'city_5f076d7f5961.so'
    actor=ct.CDLL(os.environ.get('HERO36_ACTOR',str(frozen if frozen.exists() else local)))
    actor.cast_nodes.argtypes=[ct.c_double,P];actor.cast_nodes.restype=None
    with np.load(here/'painter_local.npz') as d:
        bundle={k:d[k] for k in d.files}
    assert str(bundle['basis'])=='cubic' and len(bundle['points'])==2*len(bundle['starts'])
    return lib,actor,bundle

def curves(t):
    if np.float32(t)<np.float32(16.98) or np.float32(t)>=23:return None
    lib,actor,painter=resources()
    nodes=np.empty((131,3),'d')
    actor.cast_nodes(t,nodes.ctypes.data)
    count=260*12
    xyz=np.empty((4*count,3),'f')
    width=np.empty(len(xyz),'f')
    pigment=np.empty((3*count,3),'u1')
    emitted=lib.castCurves(nodes.ctypes.data,t,xyz.ctypes.data,width.ctypes.data,pigment.ctypes.data)
    assert emitted==count
    cast=spline(dict(basis='linear',points=xyz,radii=width,colors=pigment,
                     kinds=np.full(3*count,15,'u1')))
    n=len(painter['points'])
    xyz=np.empty((n+len(cast['points']),3),'f')
    lib.painterCurves(t,n,painter['points'].ctypes.data,xyz.ctypes.data)
    xyz[n:]=cast['points']
    cast['starts']+=n
    return dict(basis=np.array('cubic'),points=xyz,**{
        key:np.concatenate((painter[key],cast[key]))
        for key in ('radii','starts','colors','kinds','axial')})
