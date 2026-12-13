"""The one swept wet rut. Independent of render order or subframe time step."""
import numpy as np
from pathlib import Path
_ROOT=Path(__file__).resolve().parent
_cache=None
def _load():
    global _cache
    if _cache is None:
        with np.load(_ROOT/'data'/'rut_response.npz') as a:
            _cache={k:np.ascontiguousarray(a[k]) for k in a}
        with np.load(_ROOT/'data'/'prints.npz') as p:
            _cache['prints']={k:np.ascontiguousarray(p[k]) for k in p}
        count=len(_cache['prints']['wet_at'])
        _cache['prints']['faces']=np.arange(3*count,dtype='i4').reshape(-1,3)
        # A small ring pair with an ellipsoidal profile, for lifted beads.
        count=6
        a=np.arange(count)*np.pi*2/count
        ring=np.stack([np.cos(a),np.zeros(count),-np.sin(a)],1)
        _cache['unit']=np.concatenate([ring*.843-[0,.527,0],ring*.843+[0,.527,0],[[0,-1,0],[0,1,0]]])
        tri=[]
        for i in range(count):
            j=(i+1)%count
            tri.extend([(i,j,count+i),(count+i,j,count+j),(2*count,j,i),(2*count+1,count+i,count+j)])
        _cache['triangles']=np.array(tri,'i4')
    return _cache

def _normals(v,f):
    p=v[f]
    a=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0])
    q=np.stack([np.bincount(f.ravel(),np.repeat(a[:,i],3),minlength=len(v)) for i in range(3)],1)
    return (q/np.maximum(1e-12,np.linalg.norm(q,axis=1,keepdims=True))).astype('f4')

def frame(t:float):
    """Evaluate the 120 Hz wet surface at an arbitrary continuous world time."""
    t=float(t)
    if not np.isfinite(t):raise ValueError('A finite time in seconds is required')
    c=_load()
    v=c['vertices'].copy();f=c['faces'];rgb=c['colors']
    q=c['height_um']
    cursor=(t-c['start'].item())*c['hz'].item()
    if 0.<cursor<len(q)-1:
        i=int(cursor)
        frac=cursor-i
        v[:,1]+=(q[i].astype('f4')*(1-frac)+q[i+1].astype('f4')*frac)*1.e-6
    normals=_normals(v,f)
    events=c['drops']
    dt=t-events[:,0].astype(float)
    active=(dt>0)&(dt<events[:,8])
    n=int(active.sum())
    if n:
        e=events[active].astype(float);dt=dt[active,None]
        g=np.array([0,-9.80665,0])
        p=e[:,1:4]+dt*(e[:,4:7]+.5*dt*g)
        v0=e[:,4:7]+dt*g
        # Stretch in the direction of flight. The prolate deformation preserves
        # each bead's volume and is strongest immediately after launch.
        l=np.linalg.norm(v0,axis=1,keepdims=True)
        axis=v0/np.maximum(l,1.e-6)
        along=(1+l*.45)[:,None]
        across=along**-.5
        u=c['unit'][None]
        pole=(axis[:,None]*u).sum(2,keepdims=True)*axis[:,None]
        offsets=(u-pole)*across+pole*along
        gn=(u-pole)/across+pole/along
        gn/=np.maximum(1.e-8,np.linalg.norm(gn,axis=2,keepdims=True))
        new=(p[:,None]+e[:,7,None,None]*offsets).reshape(-1,3).astype('f4')
        triangles=c['triangles'][None]+(len(v)+np.arange(n,dtype='i4')*u.shape[1])[:,None,None]
        f=np.concatenate((f,triangles.reshape(-1,3)))
        v=np.concatenate((v,new))
        normals=np.concatenate((normals,gn.reshape(-1,3).astype('f4')))
        color=np.broadcast_to(np.array([67,54,36],'u1'),(triangles.size//3,3))
        rgb=np.concatenate((rgb,color))
    marks=c['prints']
    count=int(np.searchsorted(marks['wet_at'],t))
    k=np.full(len(f)+count,32,'u1')
    if count:
        k[len(f):]=31
        f=np.concatenate([f,marks['faces'][:count]+len(v)])
        v=np.concatenate([v,marks['vertices'][:3*count]])
        rgb=np.concatenate([rgb,marks['colors'][:count]])
        normals=np.concatenate([normals,marks['normals'][:3*count]])
    return dict(vertices=v,faces=f,colors=rgb,normals=normals,kinds=k)
