"""Optional diffraction through metric extrusions, with no external ray library."""
from pathlib import Path
import ctypes as ct
import numpy as np

class Screens:
    def __init__(self, boxes,lib):
        self.boxes=np.ascontiguousarray(boxes,dtype='d').reshape(-1,6)
        if not np.all(self.boxes[:,:3]<self.boxes[:,3:]):raise ValueError('Inverted box')
        self.fn=lib.skyline
        ptr=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
        self.fn.argtypes=[ptr,ptr,ct.c_int,ptr,ct.c_int,ptr]
        self.fn.restype=None
    def detour(self,src,dst):
        if src.shape!=dst.shape or src.shape[1]!=3:raise ValueError('ray shape')
        lo=np.minimum(src.min(0),dst.min(0))
        hi=np.maximum(src.max(0),dst.max(0))
        intersects=np.all((self.boxes[:,:3]<=hi)&(self.boxes[:,3:]>=lo),axis=1)
        candidates=self.boxes[intersects]
        out=np.empty(len(src),'d')
        self.fn(np.ascontiguousarray(src,'d'),np.ascontiguousarray(dst,'d'),len(src),
                candidates,len(candidates),out)
        return out

def insertion(detour,freq,c):
    """Excess pressure loss (nepers), with a soft transition at grazing."""
    # Fresnel number for the shortest path around the dominant screen.
    number=2*detour[:,None].astype('f')*(freq/c).astype('f')
    # Finite buildings leak energy through streets and openings. Limit to 19 dB.
    attenuation=.5*np.log1p(17*number)
    return np.minimum(attenuation,19*np.log(10)/20).astype('f')
