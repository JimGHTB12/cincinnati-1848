"""Ohio River public CuPy API. Keep the original allocation for river.cuh."""
import ctypes as C
from pathlib import Path
import cupy as cp
import numpy as np
ROOT=Path(__file__).resolve().parent
W,H,N=13312,2048,512
AREA=W*H
BANK=AREA+4*N*N
HYDRO=BANK+W
HULL=HYDRO+AREA
EAST=HULL+4800*400
COUNT=EAST+1536*1088

def device_source(source,directory=ROOT):
    """Inline the exact header so NVRTC's source cache sees device edits."""
    header=(Path(directory)/'river.cuh').read_text().replace('#pragma once','',1)
    return source.replace('#include "river.cuh"',header)

LIBRARY=ROOT/'libriver.so'
def _lib(library=LIBRARY):
    lib=C.CDLL(str(library))
    lib.ohio_create_mode.argtypes=[C.c_char_p,C.c_int]
    lib.ohio_create_mode.restype=C.c_void_p
    lib.ohio_sample.argtypes=[C.c_void_p,C.c_double]
    lib.ohio_sample.restype=C.c_void_p
    lib.ohio_release.argtypes=[C.c_void_p]
    lib.ohio_release.restype=None
    lib.ohio_error.restype=C.c_char_p
    return lib

class Engine:
    """One instance per device. Views remain valid but are overwritten on each sample."""
    def __init__(self,paddle=False,*,wake=True,survey=False,cast=True,directory=ROOT):
        directory=Path(directory).resolve()
        self.lib=_lib(directory/'libriver.so')
        self.device=cp.cuda.Device().id
        self.handle=self.lib.ohio_create_mode(bytes(directory),int(bool(paddle)) | (0 if wake else 2) | (4 if survey else 0) | (0 if cast else 8))
        if not self.handle:
            raise RuntimeError(self.lib.ohio_error().decode())

    def __del__(self):
        if getattr(self,'handle',None):
            with cp.cuda.Device(self.device):
                self.lib.ohio_release(self.handle)

    def sample(self,t):
        if cp.cuda.Device().id!=self.device:
            raise RuntimeError("Use the same CUDA device as the river instance")
        ptr=self.lib.ohio_sample(self.handle,float(t))
        if not ptr:
            raise RuntimeError(self.lib.ohio_error().decode())
        mem=cp.cuda.UnownedMemory(ptr,COUNT*16,self)
        view=cp.ndarray((COUNT,4),np.float32,cp.cuda.MemoryPointer(mem,0))
        stream=cp.cuda.get_current_stream()
        if stream.ptr!=0:
            ready=cp.cuda.Event(disable_timing=True)
            ready.record(cp.cuda.Stream.null)
            stream.wait_event(ready)
        return view[:AREA].reshape(H,W,4)

def storage(grid):
    """Packed CUDA allocation, including additional wave tiles and optical fields."""
    if grid.data.mem.size < COUNT*16 or grid.data.ptr!=grid.data.mem.ptr:
        raise ValueError('Pass the original sample(t) array')
    return cp.ndarray((COUNT,4),np.float32,grid.data)

def hydro(grid):
    """Velocity X,Z (m/s), bathymetric depth (m), relative sediment concentration."""
    return storage(grid)[HYDRO:HULL].reshape(H,W,4)

def banks(grid):
    """North Z, south Z, reciprocal Z spacing, centreline slope by X node."""
    return storage(grid)[BANK:HYDRO]

def runup_fields(grid):
    """Zero-copy KY patch channels, z first, spacing 1/16 m from (552,357).

    First array is (6,256,512): surface Y, dY/dX, dY/dZ, depth, U and V.
    The second is (2,255,512): receding crest Y and seconds since wet.
    The omitted final row lies outside the active wet domain. This inspects
    a version tag on the host once. CUDA consumers can call ohio::runup.
    """
    packed=storage(grid)
    if packed[AREA+152,3].item()!=1852.:
        raise ValueError('This boundary input has no active run-up patch')
    tiles=packed[AREA:BANK,3]
    current=tiles[N*N:].reshape(6,256,N)
    history=tiles[256:256+2*255*N].reshape(2,255,N)
    assert current.data.ptr==packed.data.ptr+(AREA+N*N)*16+12
    assert history.data.ptr==packed.data.ptr+(AREA+256)*16+12
    return current,history

def hull_origins(grid):
    """Return lower-left X,Z origins for the two 0.25 m distance fields."""
    z=storage(grid)[AREA+6:AREA+8,3].get()
    east=tuple(z.astype(float)) if 350<=z[0]<=560 else (536.,-224.)
    return (-750.,-22.),east

def hull_bands(grid):
    packed=storage(grid)
    return packed[HULL:EAST].reshape(400,4800,4),packed[EAST:].reshape(1088,1536,4)

def bands(grid):
    return storage(grid)[AREA:BANK].reshape(4,N,N,4)

_engines={}
def sample(t):
    d=cp.cuda.Device().id
    if d not in _engines:_engines[d]=Engine()
    return _engines[d].sample(t)

def reset():
    _engines.clear()
