"""World contract v7. Only the pinion insert. One welded CC0 hand and hairs from Seats 28/31/49. Portraits live with module."""
import ctypes as ct
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import subprocess
import numpy as np

root=Path(__file__).resolve().parent
@lru_cache(maxsize=1)
def kernel():
    city=root.parent/'living_city'
    sources=(root/'roof.cpp',root/'dermis.hpp',root/'digit31.hpp',city/'mesh.hpp',city/'weave.hpp')
    sources+=tuple(root.parent/'photoreal_humans'/f for f in ('plate49.hpp','grip_curves.hpp','dorsal.hpp','human.hpp','math49.h','cage.inl','globe.inl'))
    h=hashlib.sha256(b''.join(p.read_bytes() for p in sources)).hexdigest()[:16]
    out=root/'build'
    out.mkdir(exist_ok=True)
    obj=out/('brush28_'+h+'.so')
    if not obj.exists():
        tmp=obj.with_suffix(f'.{os.getpid()}.tmp')
        subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared','roof.cpp','-o',str(tmp)],
                       check=True,cwd=root,env=dict(os.environ,TMPDIR=str(out)))
        tmp.replace(obj)
    lib=ct.CDLL(str(obj))
    lib.brush28.argtypes=[ct.c_double,ct.c_void_p,ct.c_void_p]
    lib.brush28.restype=ct.c_void_p
    lib.release28.argtypes=[ct.c_void_p]
    lib.release28.restype=None
    P=ct.c_void_p
    lib.chart28.argtypes=[ct.c_int,P,ct.c_int,P,P,P]
    lib.chart28.restype=None
    lib.plate49.argtypes=[ct.c_int,P,P]
    lib.plate49.restype=ct.c_int
    lib.grip_problem28.argtypes=[]
    lib.grip_problem28.restype=ct.c_char_p
    return lib
@lru_cache(maxsize=4)
def _capture(t):
    lib=kernel()
    counts=(ct.c_size_t*4)()
    buffers=(ct.c_void_p*11)()
    handle=lib.brush28(t,counts,buffers)
    if not handle:raise RuntimeError(lib.grip_problem28().decode())
    try:
        n,f,j,k=counts
        result={}
        for name,shape,dtype,p in zip(('vertices','faces','colors','kinds','normals','uv'),
                           ((n,3),(f,3),(f,3),(f,),(n,3),(n,2)),('f','i','B','B','f','f'),buffers):
            arr=np.empty(shape,dtype)
            ct.memmove(arr.ctypes.data,p,arr.nbytes)
            result[name]=arr
        hair={'basis':np.array('cubic')}
        for name,shape,dtype,p in zip(('points','radii','starts','colors','kinds'),
                                ((j,3),j,k,(k,3),k),('f','f','i','B','B'),buffers[6:]):
            a=np.empty(shape,dtype)
            if a.size:ct.memmove(a.ctypes.data,p,a.nbytes)
            hair[name]=a
        return result,hair
    finally:lib.release28(handle)
def _mesh(t):
    # Callers may reindex the mesh and alter chart labels in place.
    return {k:v.copy() for k,v in _capture(float(t))[0].items()}
def _active(t):
    if not np.isfinite(t):raise ValueError('Expected finite seconds')
    # Midway between source frame centres. The hand is outside the view
    # at either boundary. No partial strand within an exposure.
    return 12.5<=24*t<65.5
def grip_curves(t:float):
    t=float(t)
    if not _active(t):return None
    return {k:v.copy() for k,v in _capture(t)[1].items()}

@lru_cache(maxsize=1)
def _bind():
    # The renderer accepts [N,2] rest UVs. Split only nail-edge indices
    # after computing continuous skin normals and flattening the welded chart.
    m=_mesh(1.56)
    uv=m['uv']
    tagged=(uv[:,0]>17.6)&(uv[:,0]<18.4)
    uv[tagged,0]-=2.
    kernel().chart28(len(m['vertices']),m['vertices'].ctypes.data,len(m['faces']),
                     m['faces'].ctypes.data,m['kinds'].ctypes.data,uv.ctypes.data)
    faces=m['faces']
    keratin=(m['kinds']==14)&(tagged[faces].sum(1)>=2)
    nail=np.zeros(len(uv),dtype=bool);nail[faces[keratin]]=True
    skin=np.zeros(len(uv),dtype=bool);skin[faces[~keratin]]=True
    edge=np.flatnonzero(nail&skin).astype('i')
    remap=np.arange(len(uv),dtype='i');remap[edge]=np.arange(len(uv),len(uv)+len(edge))
    inverse=np.r_[np.arange(len(uv),dtype='i'),edge]
    split=faces.copy()
    split[keratin]=remap[faces[keratin]]
    uv=uv[inverse]
    uv[remap[nail],0]+=2.
    assert np.array_equal(inverse[split],faces)
    marked=(uv[:,0]>17.6)&(uv[:,0]<18.4)
    assert np.array_equal(marked[split].sum(1),3*keratin)
    # All five plates share this distal chart. Only nail vertices are
    # remapped. The companion shader sees the revised U18.125 origin.
    if inverse.dtype!=np.int32 or uv.dtype!=np.float32:raise TypeError('Invalid nail buffers')
    remapped=kernel().plate49(len(uv),inverse.ctypes.data,uv.ctypes.data)
    if remapped!=int(marked.sum()) or remapped!=3853:
        raise RuntimeError(f'Unexpected nail coverage {remapped} / {marked.sum()}')
    if not (np.abs(uv[marked,0]-18.125)<.0091).all():raise RuntimeError('Invalid nail charts')
    for x in (uv,split,edge,inverse):x.flags.writeable=False
    return uv,split,edge,inverse
def frame(t:float):
    t=float(t)
    if not np.isfinite(t):raise ValueError('nonfinite shutter sample')
    if not _active(t):return {}
    m=_mesh(t)
    m['uv'],m['faces'],edge,_=_bind()
    for k in ['vertices','normals']:
        m[k]=np.concatenate((m[k],m[k][edge]))
    return m
