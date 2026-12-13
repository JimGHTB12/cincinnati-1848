"""CPU staging of vertex-motion keys. Every array is owned for the duration
of the upload. A changing topology is never interpolated."""
import numpy as np
from hashlib import sha256
def gather(mod,k,count,hz=48):
    if not 2<=count<=16:raise ValueError('Expected 2 to 16 motion keys')
    samples=np.maximum(0.,k/24 + np.linspace(-.5,.5,count)/float(hz))
    center=count//2
    first=mod.frame(float(samples[center]))
    if not first or not len(first['faces']):return None
    f=np.ascontiguousarray(first['faces'],np.int32).reshape(-1,3)
    v0=np.ascontiguousarray(first['vertices'],np.float32).reshape(-1,3)
    u=first.get('uv')
    if u is not None:
        u=np.ascontiguousarray(u,np.float32)
        assert u.shape==(len(v0),2) and np.isfinite(u).all()
    c=np.empty((len(f),4),np.uint8)
    c[:,:3]=first['colors'];c[:,3]=np.asarray(first['kinds']).ravel()
    if np.any(c[:,3]==11):raise ValueError(('mask glyph in moving geometry',mod.__file__,k))
    v=np.empty((count,*v0.shape),'f')
    n=np.empty_like(v) if first.get('normals') is not None else None
    if n is not None and first['normals'].shape!=v0.shape:return None
    for j,t in enumerate(samples):
        sample=first if j==center else mod.frame(float(t))
        if not sample or sample['vertices'].shape!=v0.shape or not np.array_equal(sample['faces'],f):return None
        v[j]=sample['vertices']
        if n is not None:n[j]=sample['normals']
        if j!=center:del sample
    assert f.min()>=0 and f.max()<len(v0)
    assert np.isfinite(v).all() and (n is None or np.isfinite(n).all())
    return v,f,c,n,u
def record(key,a):
    v,f,c,n,u=a
    row=dict(key=key,vertices=v.shape[1],triangles=len(f),kinds={int(k):int(t) for k,t in enumerate(np.bincount(c[:,3])) if t},normals=n is not None,rest=u is not None)
    row['topology_sha256']=sha256(f).hexdigest()
    if u is not None:
        row['uv_sha256']=sha256(u).hexdigest()
        row['nondegenerate_charts']={}
        for kind in [14,21,22,23,24]:
            if kind not in row['kinds']:continue
            chart=u[f[c[:,3]==kind]]
            a,b=(chart[:,1]-chart[:,0]).T,(chart[:,2]-chart[:,0]).T
            row['nondegenerate_charts'][kind]=int(np.sum(np.abs(a[0]*b[1]-a[1]*b[0])>1e-13))
    return row
