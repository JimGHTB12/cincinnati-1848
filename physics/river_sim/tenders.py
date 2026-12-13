"""Small moored boats. Rigid transforms from world rest vertices to world position."""
from functools import lru_cache
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent

@lru_cache(maxsize=1)
def _tracks():
    with np.load(ROOT/'tenders.npz') as f:
        return f['ids'].tolist(), f['centre'], f['pose']

def matrix(centre,pose):
    """Build right-handed affine matrices from surge, heave, sway, pitch, roll, yaw."""
    pitch,roll,yaw=np.moveaxis(pose[...,3:],-1,0)
    c,s=np.cos(yaw),np.sin(yaw)
    f=np.stack((c*np.cos(pitch),np.sin(pitch),s*np.cos(pitch)),axis=-1)
    z=np.stack((-s,np.zeros_like(c),c),axis=-1)
    r=np.cos(roll)[...,None]*z+np.sin(roll)[...,None]*np.cross(z,f)
    up=np.cross(r,f)
    # For the present skiffs every at-rest local X axis lies due east.
    R=np.stack([f,up,r],axis=-1)
    p=centre+pose[...,:3]-np.einsum('...ij,...j->...i',R,centre)
    return np.concatenate((R,p[...,None]),axis=-1)

def transforms(t:float):
    """A mapping from SKIFF 07..11 to 3 by 4 float64 matrices at any time."""
    ids,centre,pose=_tracks()
    if not np.isfinite(t) or not 0.<=t<=60.:raise ValueError('expected time in [0,60]')
    u=t*60
    i=min(3599,int(u))
    q=pose[i]+(u-i)*(pose[i+1]-pose[i])
    return dict(zip(ids,matrix(centre,q)))

def transform(t:float,name='SKIFF 07'):
    """world_xyz_new = world_xyz_rest @ T[:,:3].T + T[:,3]"""
    return transforms(t)[name]
