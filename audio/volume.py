"""V47. Additive transports for the module score. Import beside space.py.

delta receives Pa-like mono pressure referenced to 1 m, before stem or bus gains.
All xyz are east, up, south in metres. Positive sample index means later time.
"""
from pathlib import Path
import numpy as np
from scipy import fft, signal
import space as sp
import skiff

ROOT=Path(__file__).resolve().parent
SR=sp.SR
HITS={'messenger bight enters river':'primary','following coils touch surface':'coils'}
MODES=((94.,.216,1.0),(139.,.160,.78),(181.,.121,.54),(228.,.096,.33))


def band(f):
    return sp.ramp((f-32)/33)*sp.ramp((206-f)/65)


def convolve_moving(x,start,t,ir,cam):
    """Time-varying FIR. Partition *output* by frame with linear interpolation."""
    a,b,_=cam.takes[4]
    shift=cam.shifts[a]
    out=np.zeros((sp.N,2),'f')
    length=ir.shape[-1]
    hop=SR//24
    # A fractional emission origin is retained by a short Lagrange read.
    i0=int(round(t[0]*SR))
    offset=i0-start*SR
    pos=np.arange(1-length,hop*len(t))+offset
    base=np.floor(pos).astype(int)
    u=pos-base
    v=np.zeros(len(pos))
    for k,w in [(-1,-u*(u-1)*(u-2)/6),(0,(u+1)*(u-1)*(u-2)/2),
                (1,-(u+1)*u*(u-2)/2),(2,(u+1)*u*(u-1)/6)]:
        take=(base+k>=0)&(base+k<len(x))
        v[take]+=x[base[take]+k]*w[take]
    n=fft.next_fast_len(length+hop-1)
    alpha=np.arange(hop)/hop
    for i in range(len(t)-1):
        section=v[i*hop:i*hop+length+hop-1]
        spectra=fft.rfft(ir[i:i+2],n=n)*fft.rfft(section,n=n)
        left,right=fft.irfft(spectra,n=n)[:,:,length-1:length+hop-1]
        y=left*(1-alpha)+right*alpha
        clock=t[i]+alpha/24
        fade=np.cos(.5*np.pi*sp.ramp((clock-b+.135)/.27))
        dst=i0+i*hop+round(shift*SR)
        out[dst:dst+hop]=(y*fade).T
    return out


def mesh_delta(x,start,p,cam,key):
    with np.load(ROOT/(key+'.npz'),allow_pickle=False) as record:
        origin=sp.at(p,np.array([start,start+len(x)/SR]))
        if not np.allclose(origin,record['xyz'],rtol=0,atol=1e-4) or abs(start-float(record['start']))>1e-6:
            raise ValueError('Throw changed. Rebuild '+key+'.npz from the new contact before mixing.')
        t,ir=record['time'],record['scattered']
        if t[-1]+1e-8<min(cam.takes[4][1]+.135,start+len(x)/SR+.16):
            raise ValueError('Contact tail exceeds prepared receiver span')
        eye,right,forward=cam.pose(cam.takes[4][2],t)
        if not np.allclose(np.c_[eye,right,forward],record['pose'],rtol=0,atol=2e-6):
            raise ValueError('Different camera. Rebuild receiver probes.')
    y=convolve_moving(x,start,t,ir,cam)
    # Only the overlapping low band of the analytic hull image is replaced.
    fir=fft.fftshift(fft.irfft(band(fft.rfftfreq(8192,1/SR))))
    low=signal.oaconvolve(x,fir).astype('f')
    old=sp.binaural(low,start-4096/SR,p,cam,('hull',),only=cam.takes[4][0])
    return y-old


def cavity_drive(x,start,shot,index):
    """Phase-coherent pressure + crest load, driving damped normal modes.

    Wetting times and contact speeds are measured by the yawl probes. The
    pressure-to-flexure coupling and modal damping are design assumptions.
    """
    dt=np.arange(len(x))/SR
    force=np.zeros(len(x))
    if index:
        arrivals,loads=skiff.strikes(shot,index)
        for when,load in zip(arrivals,loads):
            i=round((when-start)*SR)
            if i<0 or i>=len(x):continue
            u=dt[:min(len(x)-i,round(.037*SR))]
            width=.0028+.0021/(.45+load)
            # Distributed contact of a wet plank, short compression then release.
            force[i:i+len(u)]+=load*(u/width)*np.exp(1-u/width)
    # Structural filtering rejects most airborne droplet fizz.
    scale=np.sqrt(np.mean(np.square(x,dtype=float)))
    drive=signal.sosfilt(signal.butter(2,305,fs=SR,output='sos'),x)
    if index:
        drive*=skiff.fraction(shot,index,start,len(x))
    drive+=scale*((6.65 if shot==4 else 10.2) if index else 0)*force
    result=np.zeros(len(x)+int(.24*SR))
    # Bow and stern couple differently to even and odd longitudinal modes.
    shape=((.75,.81,.84,.6),(1,.65,.91,.71),(.84,.64,-.86,.78),
           (.62,1.,.54,-.95),(.62,-1.,.54,.95))[index]
    for (hz,t60,weight),coupling in zip(MODES,shape):
        # Normalized unity at resonance, amplitude lifetime set by T60.
        q=np.pi*hz*t60/np.log(1000)
        b,a=signal.iirpeak(hz,q,fs=SR)
        result+=coupling*weight*signal.lfilter(b,a,np.pad(drive,(0,len(result)-len(x))))
    return np.ascontiguousarray(result*((2.65 if shot==4 else 3.8) if index else 8.0),'f')


def skiff_delta(label,x,time,cam):
    shot=3 if time<cam.takes[4][0] else 4
    idx=skiff.NAMES.index(label.split()[-1]) if label.startswith('filming yawl ') else 0
    drive=cavity_drive(x,time,shot,idx)
    # Effective area centroid along a strake, slightly above the water.
    position=skiff.position(shot,.67*skiff.POINTS[idx]+[.08,.0,.19])
    return sp.binaural(drive,time,position,cam,('direct',),only=cam.takes[shot][0],screen=False)


def delta(label,x,time,p,cam,stem):
    if stem=='timber' and label in HITS:
        return mesh_delta(x,time,p,cam,HITS[label])
    if stem=='yawl' and (label.startswith('filming yawl ') or label=='yawl under load'):
        return skiff_delta(label,x,time,cam)
    import basin
    if basin.active(label,stem):
        # Only projected voices carry to the far bank. Do not turn every
        # background murmur into its own long, artificial reverberation.
        if stem=='life' and 'call' not in label.lower() and np.mean(x*x)<10**(-2.6):
            return None
        return basin.returns(x,time,p,cam)
    return None
