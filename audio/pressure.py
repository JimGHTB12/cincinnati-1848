"""module's six-port mesh, sampled at both ears for every exposure of the impact."""
import ctypes as ct
from pathlib import Path
import hashlib, os, subprocess, tempfile
import numpy as np
from scipy import fft
from volume import band
import space as sp

ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'cache'
FS=3000
DX=sp.C*np.sqrt(3)/FS
SHAPE=(130,67,152)
ORIGIN=np.array([30.,-DX/2,12.])
NT=840
SR=sp.SR
RADIUS=.0875


def stencil(points):
    xyz=np.maximum(1.,(np.atleast_2d(points)-ORIGIN)/DX)[:,::-1]
    idx=np.floor(xyz).astype(int)
    offsets=np.array(list(np.ndindex((2,2,2))))
    frac=(xyz-idx)[:,None,:]
    weights=np.where(offsets,frac,1-frac).prod(axis=2)
    if (idx+2>=SHAPE).any() or (np.atleast_2d(points)[:,[0,2]]<ORIGIN[[0,2]]+DX).any():
        raise ValueError('Receiver or injection outside the Embassy mesh')
    cells=np.ravel_multi_index(np.moveaxis(idx[:,None,:]+offsets,-1,0),SHAPE)
    return np.ascontiguousarray(cells,'i'),np.ascontiguousarray(weights,'f')


def simulation(source,receivers):
    """Return open, full packet as [2, receiver, time], including source wavelet."""
    berth=next(b for b in sp.district.geometry('berths') if b['id']=='EMBASSY')
    CACHE.mkdir(exist_ok=True)
    cpp=ROOT/'probes.cpp'
    signature=hashlib.sha256(cpp.read_bytes()+np.ascontiguousarray(source,'d').tobytes()
        +np.ascontiguousarray(receivers,'d').tobytes()+str((berth,DX,SHAPE,NT,FS,ORIGIN)).encode()).hexdigest()
    file=CACHE/(signature+'.npy')
    if file.exists(): return np.load(file,allow_pickle=False)
    iz,iy,ix=np.ogrid[tuple(slice(n) for n in SHAPE)]
    x,y,z=ORIGIN[0]+DX*ix,ORIGIN[1]+DX*iy,ORIGIN[2]+DX*iz
    water=np.broadcast_to(iy==0,SHAPE).copy()
    hull=(abs(x-berth['x'])<berth['L']/2)&(y<4.95)&(abs(z-berth['z'])<berth['B']/2)
    border=np.minimum(np.minimum(ix,SHAPE[2]-1-ix),np.minimum(iz,SHAPE[0]-1-iz))
    sponge=np.exp(-.26*np.clip(1-np.minimum(border,SHAPE[1]-1-iy)/18,0,1)**3)
    src,sw=stencil(source)
    dst,dw=stencil(receivers)
    u=np.pi*92*(np.arange(NT)/FS-.022)
    excitation=((1-2*u*u)*np.exp(-u*u)).astype('f')
    results=[]
    with tempfile.TemporaryDirectory(dir=CACHE) as folder:
        so=Path(folder)/'scatter.so'
        subprocess.run(['g++','-O3','-shared','-fPIC','-std=c++17',str(cpp),'-o',str(so)],check=True)
        run=ct.CDLL(str(so)).scatter3d
        run.argtypes=[ct.c_int]*4+[ct.c_void_p]*8+[ct.c_int]
        run.restype=None
        for mask in (water,water|hull):
            if mask.ravel()[src].any() or mask.ravel()[dst].any():
                raise ValueError('Probe or source inside solid, regenerate geometry for this throw')
            mute=np.ascontiguousarray(mask,'B')
            damping=np.ascontiguousarray(sponge*(~mask),'f')
            out=np.zeros((NT,len(dst)),'f')
            args=(mute,damping,excitation,src,sw,dst,dw,out)
            run(*SHAPE[::-1],NT,*[a.ctypes.data for a in args],len(dst))
            results.append(out.T)
        data=np.ascontiguousarray(results)
        np.save(Path(folder)/'tmp.npy',data,allow_pickle=False)
        os.replace(Path(folder)/'tmp.npy',file)
    return data


def pose_grid(cam,time,duration,source):
    a,b,curve=cam.takes[4]
    t=np.arange(np.floor(max(a,time)*24),np.ceil(min(b+.135,time+duration+.2)*24)+1)/24
    eye,right,forward=cam.pose(curve,t)
    receivers=eye[:,None,:]+np.array([-1,1])[None,:,None]*RADIUS*right[:,None,:]
    # First probe is an exact reproduction of the module calibration pose.
    return t,eye,right,np.vstack((curve(497/24)[:3],receivers.reshape(-1,3)))


def kernels(cam,time,duration,source):
    """Scattered/open pressure transfer referenced to the physical direct arrival.

    Direct sound and surface reflection cancel before regularized division.
    Anchor the scattered component to the module wind-corrected direct clock.
    """
    t,eye,right,receivers=pose_grid(cam,time,duration,source)
    data=simulation(source,receivers)
    n=16384
    f=fft.rfftfreq(n,1/SR)
    # n / 16 samples at 3 kHz have exactly the desired frequency spacing.
    op,full=fft.rfft(data[:,1:].astype(float),n//16,axis=-1)
    power=np.abs(op)**2
    ratio=(full-op)*op.conj()/(power+.0004*power.max(axis=1,keepdims=True))
    q,ray,d,g,_=sp.rays(source,t,eye,'direct')
    side=(right*ray).sum(axis=1).clip(-1,1)
    # Mesh already observes the two geometrical delays. Restore only the
    # extra arc around the head for the direct reference of the ratio.
    itd=RADIUS*(np.arcsin(side)+side)/sp.C
    delay=((t-q)[:,None]-itd[:,None]*np.array([-.5,.5])).ravel()
    freq=f[:ratio.shape[1]]
    spec=ratio*band(freq)*np.exp(-2j*np.pi*freq*delay[:,None])
    spec*=np.repeat(g,2)[:,None]*np.exp(-np.repeat(d,2)[:,None]*sp.air(freq)*np.log(10)/20)
    ir=fft.irfft(spec,n=n)[:,:7680].copy()
    u=np.arange(ir.shape[1])/SR
    ir*=sp.ramp((u-delay[:,None])/.002)*sp.ramp((.16-u)/.04)
    return t,ir.reshape(len(t),2,-1).astype('f'),data[:,0]


