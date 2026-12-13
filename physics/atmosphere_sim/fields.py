"""Sunday sky and optional dynamic flow volumes. One CUDA context per Engine."""
import ctypes as C
import json
from pathlib import Path
import os
import cupy as cp

ROOT = Path(__file__).resolve().parent
LIBRARY = Path(os.environ.get('ATM_LIBRARY',ROOT/'libatmosphere.so')).resolve()
_lib = C.CDLL(str(LIBRARY))


def _fn(name, result, *args):
    f = getattr(_lib, 'atm_'+name)
    f.argtypes, f.restype = args, result
    return f


_P, _I = C.c_void_p, C.c_int
_new = _fn('new', _P, C.c_char_p, _I)
_destroy = _fn('destroy', None, _P)
_bytes = _fn('bytes', _I)
_reset = _fn('reset', None, _P)
_sample = _fn('sample', _P, _P, C.c_double)
_error = _fn('error', C.c_char_p)
_count = _fn('count', _I, _P)
_volume = _fn('volume', _P, _P, _I, C.POINTER(C.c_float))


class Engine:
    def __init__(self, quality=1, *, directory=ROOT):
        self.quality = quality
        self.directory = Path(directory).resolve()
        self.profile = os.environ.get('ATM_PROFILE', 'day')
        name = 'day' if self.profile in ('cinema','cumulus') else self.profile
        self.record_file = self.directory/(name+'.json')
        self.device = cp.cuda.Device()
        self.ptr = _new(os.fsencode(self.directory), quality)
        if not self.ptr:
            raise RuntimeError(_error().decode())
        self.ready = False

    def __del__(self):
        if getattr(self, 'ptr', None):
            with self.device:
                _destroy(self.ptr)
            self.ptr = None

    def _view(self, ptr, shape, dtype):
        size = int(cp.dtype(dtype).itemsize)
        for n in shape:
            size *= n
        mem = cp.cuda.UnownedMemory(ptr, size, self)
        return cp.ndarray(shape, dtype, memptr=cp.cuda.MemoryPointer(mem, 0))

    def sample(self, t):
        """Borrowed CUDA scene, ready on the calling stream. Consume before advancing."""
        with self.device:
            ptr = _sample(self.ptr, float(t))
            if not ptr:
                raise RuntimeError(_error().decode())
            stream = cp.cuda.get_current_stream()
            if stream.ptr:
                ready = cp.cuda.Event(disable_timing=True)
                ready.record(cp.cuda.Stream.null)
                stream.wait_event(ready)
            self.ready = True
            return self._view(ptr, (_bytes(),), cp.uint8)

    def reset(self):
        _reset(self.ptr)
        self.ready = False

    def grids(self):
        """Named GPU fields and their exact cell-centre transforms in world space."""
        items = self.volumes()
        names = list(json.loads(self.record_file.read_text())) if self.record_file.is_file() else []
        if not names:
            names = [str(i) for i in range(len(items))]
        if len(names) != len(items):
            raise ValueError('Profile names do not match the loaded domains')
        axes = ((0.,0.,1.), (0.,1.,0.), (-1.,0.,0.))
        return {key:dict(values=v, origin_xyz=o, spacing_m=h, axes_xyz=axes)
                for key, (v,o,h) in zip(names,items)}

    def volumes(self):
        """List of (array[z,y,x,4], world_origin, cell_spacing) on device."""
        if not self.ready:
            raise RuntimeError('sample a time before requesting volumes')
        result = []
        with self.device:
            for i in range(_count(self.ptr)):
                info = (C.c_float * 7)()
                p = _volume(self.ptr, i, info)
                shape = tuple(map(int, info[:3][::-1]))+(4,)
                result.append((self._view(p, shape, cp.float32), tuple(info[3:6]), info[6]))
        return result


_instances = {}


def _engine():
    key = cp.cuda.runtime.getDevice()
    if key not in _instances:
        _instances[key] = Engine(int(os.getenv('ATM_QUALITY', '1')))
    return _instances[key]


def sample(t):
    return _engine().sample(t)


def volumes():
    return _engine().volumes()


def grids():
    return _engine().grids()


def reset():
    for e in _instances.values():
        e.reset()
