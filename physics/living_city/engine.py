"""Dependency-free C++17 mesh kernel; Python owns the returned contiguous buffers."""
import ctypes as ct
import hashlib
from functools import lru_cache
import importlib.util
import os
from pathlib import Path
import subprocess
import numpy as np

root=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('living_contacts',root/'contacts.py')
c=importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)
dem_path=root.parent/'terrain_levee/data/contact.npy'
dem=np.load(dem_path,mmap_mode='r') if dem_path.is_file() else None
paving_path=root.parent/'terrain_levee/data/street_mm.npy'
paving=np.load(paving_path,mmap_mode='r') if paving_path.is_file() else None
if paving is not None:
    assert paving.shape==(1537,20865) and paving.dtype==np.int8 and paving.flags.c_contiguous
if dem is not None:
    assert dem.shape==(8641,11649) and dem.dtype==np.int8 and dem.flags.c_contiguous
def kernel_files(directory):
    paths=['hero_sculpt/drape.hpp', 'hero_sculpt/groom.hpp', 'hero_sculpt/hero.hpp', 'hero_sculpt/pelt.hpp', 'hero_sculpt/poll.hpp', 'hero_sculpt/textile.hpp', 'hero_sculpt_v2/horse_detail.hpp', 'uncanny_life/curves28.inl', 'uncanny_life/equine.hpp', 'uncanny_life/face31.hpp', 'uncanny_life/portrait.hpp', 'uncanny_life/rig28.hpp', 'uncanny_life/stance28.hpp', 'photoreal_humans/cage.inl', 'photoreal_humans/globe.inl', 'photoreal_humans/human.hpp', 'photoreal_humans/math49.h', 'photoreal_humans/refinement.hpp', 'xpbd_cloth_equine/actor50.hpp', 'xpbd_cloth_equine/coat50.hpp', 'xpbd_cloth_equine/curves50.inl', 'xpbd_cloth_equine/dq.hpp', 'xpbd_cloth_equine/horse50.hpp']
    return [directory/'city.cpp',*sorted(directory.glob('*.hpp')),*[directory.parent/p for p in paths]]
def compile_kernel():
    sources=kernel_files(root)
    digest=hashlib.sha256(b''.join(s.read_bytes() for s in sources)).hexdigest()[:12]
    so=root/f'city_{digest}.so'
    if not so.exists():
        tmp=so.with_suffix(f'.{os.getpid()}.tmp')
        subprocess.run(['g++','-std=c++17','-O3','-fPIC','-pthread','-shared','city.cpp','-o',str(tmp)],cwd=root,check=True,env=dict(os.environ,TMPDIR=str(root)))
        tmp.replace(so)
    return ct.CDLL(str(so))

os.environ["CINE50_DIR"]=str(root.parent/"xpbd_cloth_equine")
lib=compile_kernel()
ptr=ct.c_void_p
lib.build.argtypes=[ct.c_double,ptr,ct.c_int,ptr,ptr]
lib.build.restype=ptr
lib.contact_map.argtypes=[ptr]
lib.contact_map.restype=None
lib.street_map.argtypes=[ptr]
lib.street_map.restype=None
lib.set_bind.argtypes=[ct.c_bool]
lib.set_bind.restype=None
lib.rest_uv.argtypes=[ptr,ptr]
lib.rest_uv.restype=None
lib.release.argtypes=[ptr]
lib.release.restype=None

def linen():
    path=root/'linen.npy'
    if not path.exists() or path.stat().st_mtime_ns<(root/'laundry.hpp').stat().st_mtime_ns:
        stream=np.empty((1441,6,12,17,3),'f')
        lib.bake.argtypes=[ptr]
        lib.bake.restype=None
        lib.bake(stream.ctypes.data)
        assert np.isfinite(stream).all()
        tmp=path.with_suffix(f'.{os.getpid()}.npy')
        np.save(tmp,stream)
        tmp.replace(path)
    return np.load(path,mmap_mode='r')

cloth=linen()
def pose_data(t):
    t=float(t)
    if not np.isfinite(t):raise ValueError('Expected finite seconds')
    d=c.travel(t)
    x,z=c.X0+d*c.FX,c.Z0+d*c.FZ
    b=c.bed(x,z)
    pos=c.positions(t)-[x,b,z]
    local=pos@np.array([[c.FX,0,-c.FZ],[0,1,0],[c.FZ,0,c.FX]])
    data=np.r_[x,b,z,d,c.smooth((c.travel(16)-d)/1.3),c.carriage(t),c.carriage(42),local.ravel()]
    return data
def sockets(t):
    out=np.zeros((42,36,3),'d')
    data=pose_data(t)
    lib.contact_map(dem.ctypes.data if dem is not None else None)
    lib.street_map(paving.ctypes.data if paving is not None else None)
    lib.actor_sockets(t,data.ctypes.data,out.ctypes.data)
    return out
lib.actor_sockets.argtypes=[ct.c_double,ptr,ptr]
lib.actor_sockets.restype=None
def _emit(t,group,unwrap=False):
    t=float(t)
    data=pose_data(t)
    if group in (0,7):
        u=min(1440.,max(0.,24*t))
        i=min(int(u),1439)
        data=np.concatenate((data,(cloth[i]+(u-i)*(cloth[i+1]-cloth[i])).ravel()))
    counts=(ct.c_size_t*2)()
    buffers=(ptr*5)()
    lib.contact_map(dem.ctypes.data if dem is not None else None)
    lib.street_map(paving.ctypes.data if paving is not None else None)
    lib.set_bind(unwrap)
    handle=lib.build(t,data.ctypes.data,group,counts,buffers)
    try:
        n,f=counts
        if unwrap:
            uv=np.zeros((n,2),dtype='f4')
            lib.rest_uv(handle,uv.ctypes.data)
            uv.flags.writeable=False
            return uv
        result={}
        for name,shape,dtype,p in zip(('vertices','faces','colors','kinds','normals'),((n,3),(f,3),(f,3),(f,),(n,3)),('f','i','B','B','f'),buffers):
            arr=np.empty(shape,dtype)
            if arr.size:ct.memmove(arr.ctypes.data,p,arr.nbytes)
            result[name]=arr
        return result
    finally:
        lib.release(handle)
@lru_cache(maxsize=8)
def _rest(group):
    # Independent of first seek or call ordering, no frame-to-frame drift.
    return _emit(0.,group,unwrap=True)

def sample(t,group=0):
    mesh=_emit(t,group)
    if group>=0:
        uv=_rest(group)
        if len(uv)!=len(mesh['vertices']):raise RuntimeError('rest topology changed')
        mesh['uv']=uv
    return mesh
if __name__=='__main__':
    static=sample(0,-1)
    print({k:v.shape for k,v in static.items()})
    np.savez(root/'pending.npz',**static)
    (root/'pending.npz').replace(root/'scene.npz')

# k45 separate round cubics, in fixed coach/Kentucky/groom/gig order.
lib.curves50.argtypes=[ct.c_double,ptr,ptr,ptr]
lib.curves50.restype=None
def equine_curves(t):
    t=float(t)
    if not np.isfinite(t):raise ValueError('Expected finite seconds')
    d=c.travel(t)
    x,z=c.X0+d*c.FX,c.Z0+d*c.FZ
    b=c.bed(x,z)
    pos=c.positions(t)-[x,b,z]
    local=pos@np.array([[c.FX,0,-c.FZ],[0,1,0],[c.FZ,0,c.FX]])
    data=np.r_[x,b,z,d,c.smooth((c.travel(16)-d)/1.3),c.carriage(t),c.carriage(42),local.ravel()]
    sizes=(ct.c_int*2)();buf=(ptr*4)()
    lib.contact_map(dem.ctypes.data if dem is not None else None)
    lib.street_map(paving.ctypes.data if paving is not None else None)
    lib.curves50(t,data.ctypes.data,sizes,buf)
    n,k=sizes
    result=dict(basis=np.array('cubic'),kinds=np.full(k,45,'u1'))
    for i,(name,shape,dtype) in enumerate(zip(('points','radii','starts','colors'),((n,3),n,k,(k,3)),('f','f','i','u1'))):
        a=np.empty(shape,dtype)
        ct.memmove(a.ctypes.data,buf[i],a.nbytes)
        result[name]=a
    return result

"""Human-only cubic stream for the ensemble. The caller owns the returned arrays."""
import ctypes as ct
import numpy as np
def human_curves(lib,rows,t):
    data=np.ascontiguousarray(rows,dtype='d')
    if data.shape!=(42,36,3) or not np.isfinite(data).all() or not np.isfinite(t):
        raise ValueError('Expected 42 x 36 x 3 live socket buffer and finite seconds')
    ptr=ct.c_void_p
    sizes=(ct.c_int*2)();buf=(ptr*5)()
    lib.curves28.argtypes=[ct.c_double,ptr,ptr,ptr]
    lib.curves28.restype=ct.c_int
    code=lib.curves28(float(t),data.ctypes.data,sizes,buf)
    if code:raise RuntimeError(f'Invalid human groom inputs or CC0 topology ({code})')
    n,k=sizes
    result=dict(basis=np.array('cubic'))
    for name,shape,dtype,src in zip(('points','radii','starts','colors','kinds'),
            ((n,3),n,k,(k,3),k),('f','f','i','u1','u1'),buf):
        a=np.empty(shape,dtype)
        if a.nbytes:ct.memmove(a.ctypes.data,src,a.nbytes)
        result[name]=a
    return result

def human_curves_at(t):
    """Only human strands, in world metres. organic_sheen owns the union."""
    return human_curves(lib,sockets(t),t)
