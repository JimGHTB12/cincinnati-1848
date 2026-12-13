"""Sub-120 Hz auditory pressure from individual advected eddies near each ear.

module's camera-relative air layer for A13i. Uses the observed yaw,
pitch and roll to project flow onto ears. Airflow and wet-hair attenuation
are hypotheses. No stationary broadband noise or automatic gain control.
"""
import numpy as np
from scipy import signal
import space as sp
import weather

RATE=960
SR=sp.SR
DENSITY=1.2


def local(cam,shot):
    """Continuous overlapping plumes outside each camera cut, in source time."""
    a,b,curve=cam.takes[shot]
    shift=cam.shifts[a]
    left=.16
    start=round((a+shift-left)*RATE)
    end=round((b+shift+left)*RATE)
    t=np.arange(start,end)/RATE-shift
    low,high=curve.x[[0,-1]]
    eye,right,forward=cam.pose(curve,t)
    v=curve(np.clip(t,low,high),1)[:,:3]
    flow=weather.wind_ratio(eye)[:,None]*weather.WIND-v
    rng=np.random.default_rng([1848,47,shot])
    gust_time=np.arange(t[0]-.6,t[-1]+.8,.19)
    gust=rng.uniform(-.19,.23,(len(gust_time),3))
    flow+=np.column_stack([np.interp(t,gust_time,g) for g in gust.T])
    speed=sp.length(flow)
    # Pressure fluctuations are a small fraction of stagnation pressure.
    # A smooth cap accounts for the separation of streamlines at a brow.
    magnitude=.5*DENSITY*speed**2/(1+speed**2/2.25)
    side=np.sum(sp.unit(flow)*right,axis=1)
    front=-np.sum(sp.unit(flow)*forward,axis=1)
    rms=magnitude*(.72+.28*np.maximum(0,front))
    result=np.zeros((len(t),2))
    # Point vortex cores (few mm to cm) convect past the entrance to the
    # canal. A bipolar derivative has no sustained static pressure offset.
    for ear,sign in enumerate((-1,1)):
        n=rng.poisson(len(t)*370/RATE)
        ticks=rng.uniform(0,len(t),n)
        index=ticks.astype(int)
        radius=np.clip(rng.lognormal(np.log(.006),.51,n),.0025,.032)
        width=np.clip(radius/np.maximum(speed[index],.12),.002,.037)
        weight=rng.choice([-1,1],n)*rng.lognormal(-.29,.42,n)
        gain=rms[index]*(1-.46*sign*side[index])
        for tick,dur,force in zip(ticks,width,weight*gain):
            half=5*dur*RATE
            i=max(0,int(tick-half))
            j=min(len(t),int(tick+half)+1)
            u=(np.arange(i,j)-tick)/(dur*RATE)
            result[i:j,ear]+=force*u*np.exp(-.5*u*u)
    # High-pass the pressure below hearing. Shape the local layer with a
    # steep ear entrance low-pass. The external air bed remains in A13.
    sos=signal.butter(5,[34,99],btype='bandpass',fs=RATE,output='sos')
    result=signal.sosfiltfilt(sos,result,axis=0)
    result=signal.resample_poly(result,SR//RATE,1,axis=0)
    clock=start/RATE+np.arange(len(result))/SR-shift
    weight=sp.ramp((clock-a+left)/(2*left))*sp.ramp((b-clock+left)/(2*left))
    return start*(SR//RATE),result*np.sqrt(weight[:,None])


def render(cam):
    y=np.zeros((sp.N,2),'f')
    for shot in cam.order:
        first,part=local(cam,shot)
        lo,hi=max(0,first),min(sp.N,first+len(part))
        y[lo:hi]+=part[lo-first:hi-first]
    # A design coefficient on pressure at the ear relative to the indoor
    # 1 m reference in the score. Applied before breeze bus gain and fades.
    return y*.00049


if __name__=='__main__':
    import mixdown
    from pathlib import Path
    cam=sp.Camera(sp.HERE/'inputs/cabinet.csv')
    y=render(cam)*mixdown.trimmer()*10**((30.75+mixdown.TRIM['breeze'])/20)
    np.save(Path(__file__).parent/'.working/eddy.npy',y)
    f,p=signal.welch(y,SR,nperseg=48000,axis=0)
    print('rms, peak, fraction below 120 Hz',20*np.log10(np.std(y)),20*np.log10(abs(y).max()),p[f<120].sum()/p.sum())
    print(10*np.log10(np.mean(y.reshape(10,-1)**2,axis=1)))
