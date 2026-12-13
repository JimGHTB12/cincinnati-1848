"""Split only deployed k10 cloth at load. Preserve all donor files and fastenings."""
from pathlib import Path
import ctypes as ct
from hashlib import sha256
import numpy as np
lib=ct.CDLL(str(Path(__file__).with_name("breeze46.so")))
for fn in (lib.panel46,lib.flags46):
    fn.argtypes=[ct.c_double,ct.c_void_p,ct.c_int,ct.c_void_p]
    fn.restype=None
lib.bind46.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.bind46.restype=None
lib.panel46.argtypes=lib.panel46.argtypes+[ct.c_void_p]
def prepare(data,record):
    global _panels,_bounds,_table
    source=dict(data)
    v,f=source['vertices'],source['faces']
    # Do not clip deployed panels in Y. The mapped frontage raises the
    # upper beam, but preserves the full nine-bolt connectivity and order.
    ix=np.flatnonzero(source['kinds']==10)
    # Two small rolled remnants remain tied to the rear beam. Complete
    # nine-bolt covers use 26,406 contiguous faces in this generation.
    runs=np.split(ix,np.where(np.diff(ix)>1)[0]+1)
    covers=[a for a in runs if len(a)==26406]
    if len(covers)!=8 or sum(len(a)==52 for a in runs)!=2:
        raise ValueError('Changed Cassilly layout, check panel grouping')
    move=np.concatenate(covers)
    mask=np.ones(len(f),bool);mask[move]=False
    verts=[];faces=[];bounds=[]
    for i,a in enumerate(covers):
        ids,remap=np.unique(f[a],return_inverse=True)
        if len(ids)!=14220:raise ValueError('Changed canopy connectivity')
        if sha256(remap.astype('<i4')).hexdigest()!='f32c706a368d0e8051ebf7c88e615416a439e95514797d0aa720a7b163523270':
            raise ValueError('Reordered canopy faces')
        p=v[ids]
        if np.any(source['normals'][ids]):raise ValueError('Authored normals require transport')
        lo,hi=p.min(0),p.max(0)
        if not (4.0<hi[0]-lo[0]<7.2 and -76.1<lo[2]<-75.6 and 2.2<hi[2]-lo[2]<3.3):
            raise ValueError('Recheck awning supports')
        bounds.append((lo[0],hi[0],lo[2],hi[2]))
        verts.append(p);faces.append(remap.reshape(-1,3)+i*14220)
    _bounds=np.array(bounds,'d')
    _panels=dict(vertices=np.concatenate(verts),faces=np.concatenate(faces).astype('i'),
                 colors=source['colors'][move],kinds=source['kinds'][move])
    if not np.array_equal(_panels['vertices'][_panels['faces']],v[f[move]]):
        raise ValueError('Changed cloth transfer')
    _table=np.empty((len(covers),14220,7),'d')
    for i,b in enumerate(_bounds):
        lib.bind46(verts[i].ctypes.data,len(verts[i]),b.ctypes.data,_table[i].ctypes.data)
    record.setdefault('breeze46',{}).update(removed=len(move),source=len(f),static=int(mask.sum()),extent=_bounds.tolist())
    return {k:a[mask] if k in ('faces','kinds','colors') else a for k,a in source.items()}
def frame(t):
    v=_panels['vertices'].copy()
    for i,b in enumerate(_bounds):
        lib.panel46(t,v[i*14220:].ctypes.data,14220,b.ctypes.data,_table[i].ctypes.data)
    return dict(_panels,vertices=v)
def flags(boat,record):
    sockets=np.ascontiguousarray(boat._origin.reshape(-1,3),'d')
    if boat._nv_flag!=len(sockets)*43*11:
        raise ValueError('Changed pennant grid')
    def at(t):
        pts=np.empty((boat._nv_flag,3),'f')
        lib.flags46(t,sockets.ctypes.data,len(sockets),pts.ctypes.data)
        return dict(boat._static,vertices=pts)
    # module's existing callback supplies a prefix inside the skiff/rope mesh.
    boat._pennants=at
    record.setdefault('breeze46',{})['flags']=len(sockets)
