"""World contract v7. Only the pinion insert. Portraits live with module."""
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
    sources=(root/'grip.cpp',root/'grip.hpp',root/'cage.hpp',root/'motion.hpp',root/'skin.hpp',city/'mesh.hpp',city/'weave.hpp')
    h=hashlib.sha256(b''.join(p.read_bytes() for p in sources)).hexdigest()[:16]
    out=root/'build'
    out.mkdir(exist_ok=True)
    obj=out/('brush31_'+h+'.so')
    if not obj.exists():
        tmp=obj.with_suffix(f'.{os.getpid()}.tmp')
        subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared','grip.cpp','-o',str(tmp)],
                       check=True,cwd=root,env=dict(os.environ,TMPDIR=str(out)))
        tmp.replace(obj)
    lib=ct.CDLL(str(obj))
    lib.brush31.argtypes=[ct.c_double,ct.c_void_p,ct.c_void_p]
    lib.brush31.restype=ct.c_void_p
    lib.release31.argtypes=[ct.c_void_p]
    lib.release31.restype=None
    return lib
def _mesh(t):
    lib=kernel()
    counts=(ct.c_size_t*2)()
    buffers=(ct.c_void_p*6)()
    handle=lib.brush31(t,counts,buffers)
    try:
        n,f=counts
        result={}
        for name,shape,dtype,p in zip(('vertices','faces','colors','kinds','normals','uv'),
                           ((n,3),(f,3),(f,3),(f,),(n,3),(n,2)),('f','i','B','B','f','f'),buffers):
            arr=np.empty(shape,dtype)
            ct.memmove(arr.ctypes.data,p,arr.nbytes)
            result[name]=arr
        return result
    finally:lib.release31(handle)

@lru_cache(maxsize=1)
def _bind():
    uv=_mesh(1.56)['uv']
    uv.flags.writeable=False
    return uv
def frame(t:float):
    t=float(t)
    if not np.isfinite(t):raise ValueError('nonfinite shutter sample')
    # Outside the macro shot there is no floating forearm in wide views.
    if not .55<=t<=2.6:return {}
    m=_mesh(t)
    m['uv']=_bind()
    return m
