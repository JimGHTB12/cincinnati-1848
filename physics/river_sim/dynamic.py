"""Animated debris in the director v8 mesh format, no GPU context needed."""
import numpy as np
from pathlib import Path
from functools import lru_cache

@lru_cache(maxsize=2)
def _load(survey=False,directory=None):
    root=Path(directory or Path(__file__).resolve().parent)
    with np.load(root/('survey/drift.npz' if survey else 'drift.npz')) as f:
        return dict(f)

def frame(t:float,*,survey=False,directory=None,hoof_spray=True):
    """Disable hoof_spray when the separate continuous splash solver is present."""
    if not np.isfinite(t) or t<0 or t>60:raise ValueError('expected finite t in [0,60]')
    d=_load(survey,directory)
    u=min(1440.,max(0.,t*24))
    i=min(1439,int(u))
    a=d['track'][i]
    p=a+(u-i)*(d['track'][i+1]-a)
    c,s=np.cos(p[:,3]),np.sin(p[:,3])
    B=np.stack([c,p[:,4],s,-s,p[:,5],c],1).reshape(-1,2,3)
    B/=np.linalg.norm(B,axis=2,keepdims=True)
    y=np.cross(B[:,1],B[:,0])
    y/=np.linalg.norm(y,axis=1,keepdims=True)
    R=np.stack([B[:,0],y,np.cross(B[:,0],y)],1)
    idx=d['owner']
    verts=np.einsum('vi,vij->vj',d['local'],R[idx])+p[idx,:3]
    out=dict(vertices=np.ascontiguousarray(verts,dtype='f'),faces=d['faces'],colors=d['colors'],kinds=d['kinds'])

    mist=spray(t,directory=directory,survey=survey) if hoof_spray else None
    if mist is not None:
        mist['faces']+=len(verts)
        return {k:np.concatenate((out[k],mist[k])) for k in out}
    return out

@lru_cache(maxsize=1)
def _droplets(directory=None,survey=False):
    # Lift short ballistic sheets only at observed downward surface crossings.
    rng=np.random.default_rng(24091848)
    root=Path(directory or Path(__file__).resolve().parent)
    hits=np.load((root/'survey' if survey else root)/'entries.npy')
    rows=[]
    for t,x,z,s in hits:
        for _ in range(round(s*56)):
            angle=rng.uniform(-np.pi,np.pi)
            cx,cz=np.cos(angle),np.sin(angle)
            speed=rng.uniform(.28,1.17)*s
            rows.append((t+rng.uniform(0,.043),x+.065*cx,z+.065*cz,
                         speed*cx+.22,rng.uniform(.44,1.45)*s,speed*cz-.14,
                         rng.uniform(.0014,.0053),rng.uniform(.3,1.1)))
    return np.asarray(rows,'f')

def spray(t,directory=None,survey=False):
    drops=_droplets(directory,survey)
    age=t-drops[:,0]
    idx=(age>=0)&(age<drops[:,4]*2/9.81)
    a=age[idx];d=drops[idx]
    if not len(a):return None
    p=np.stack([d[:,1]+d[:,3]*a,.003+d[:,4]*a-4.905*a*a,d[:,2]+d[:,5]*a],1)
    v=np.array([[1,0,0],[-1,0,0],[0,1.45,0],[0,-1.45,0],[0,0,1],[0,0,-1]],'f')
    f=np.array([[0,2,4],[2,1,4],[1,3,4],[3,0,4],[2,0,5],[1,2,5],[3,1,5],[0,3,5]],'i')
    return dict(vertices=(p[:,None,:]+v*d[:,6,None,None]).reshape(-1,3).astype('f'),
        faces=(f+np.arange(len(a),dtype='i')[:,None,None]*6).reshape(-1,3),
        colors=np.repeat(np.uint8(d[:,7,None]*[162,159,134]),8,axis=0),kinds=np.full(len(a)*8,6,'B'))
