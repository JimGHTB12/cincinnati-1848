"""Lumen geometry bridge. All evolution is in the deterministic C++ kernel."""
from pathlib import Path
import ctypes as ct
from functools import lru_cache
import numpy as np

base=Path(__file__).resolve().parent
lib=ct.CDLL(str(base/'landing46.so'))
lib.sample46.argtypes=[ct.c_double,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.sample46.restype=ct.c_void_p
lib.free46.argtypes=[ct.c_void_p]
lib.free46.restype=None
lib.uv46.argtypes=[ct.c_void_p,ct.c_void_p]
lib.uv46.restype=None
_grid=base.parent/'terrain_levee/data/contact.npy'
if not _grid.is_file():
    _grid=base.parents[1]/'director/r2stage/modules/terrain_levee/data/contact.npy'
_contact=np.load(_grid,allow_pickle=False,mmap_mode='r')
if _contact.shape!=(8641,11649) or _contact.dtype!=np.int8 or not _contact.flags.c_contiguous:
    raise ValueError('Invalid terrain contact grid')

@lru_cache(maxsize=16)
def _uv(mask):
    bounds=np.empty((39,2),np.int32)
    buffers=(ct.c_void_p*5)()
    ptr=lib.sample46(0.,_contact.ctypes.data,-mask,bounds.ctypes.data,buffers)
    if not ptr:
        raise MemoryError('Rest pose')
    try:
        uv=np.zeros((int(bounds[-1,0]),2),np.float32)
        lib.uv46(ptr,uv.ctypes.data)
        uv.flags.writeable=False
        return uv
    finally:
        lib.free46(ptr)

def sample(t,mask=127):
    if not np.isfinite(t) or not 0<=t<=60 or not 0<mask<128:
        raise ValueError('Invalid shutter sample')
    ranges=np.empty((39,2),np.int32)
    data=(ct.c_void_p*5)()
    ptr=lib.sample46(t,_contact.ctypes.data,mask,ranges.ctypes.data,data)
    if not ptr:
        raise MemoryError('Landing mesh')
    try:
        nv,nf=map(int,ranges[-1])
        def buf(i,n,kind):
            return np.ctypeslib.as_array((kind*n).from_address(data[i])).copy()
        mesh=dict(vertices=buf(0,3*nv,ct.c_float).reshape(-1,3),
                  faces=buf(1,3*nf,ct.c_int).reshape(-1,3),
                  colors=buf(2,3*nf,ct.c_uint8).reshape(-1,3),
                  kinds=buf(3,nf,ct.c_uint8),
                  normals=buf(4,3*nv,ct.c_float).reshape(-1,3))
        mesh["uv"]=_uv(mask)
        if len(mesh["uv"])!=nv:raise RuntimeError("Rest topology changed")
        return mesh,ranges
    finally:
        lib.free46(ptr)

def frame(t):
    return sample(float(t))[0]
