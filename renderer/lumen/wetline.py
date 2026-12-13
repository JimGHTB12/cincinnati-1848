"""Small open boat test track. Air entrainment in little clumps near the chine.
No recordings. Distances in metres. This is an isolated near-field stem."""
from pathlib import Path
import numpy as np
from scipy import signal as sp
from scipy.io.wavfile import write
R=48000
rg=np.random.default_rng(91024)
def band(x,lo,hi):
    return sp.sosfilt(sp.butter(2,(lo,hi),btype='bandpass',output='sos',fs=R),x)
def generate():
    N=60*R;out=np.zeros((N,2))
    for side in (-1,1):
        r=np.arange(N)/R
        # Wave packet impacts, local pitch/heave period from camera model
        speed=abs(.052*2.37*np.cos(2.37*r)+.108*np.cos(3.6*r)+side*.009*np.cos(1.56*r))
        bed=band(rg.normal(size=N),98,1330)
        amp=sp.sosfilt(sp.butter(2,4,fs=R,output='sos'),rg.normal(size=N))
        bed*=.042*(.6+speed*3)*np.clip(1+amp*20,.21,1.9)
        for _ in range(560):
            t=rg.uniform(0,59.5);i=int(t*R)
            if speed[i]*3.2<rg.random():continue
            W=rg.uniform(.061,.38);m=int(W*R)
            vol=rg.uniform(.35,1.)*speed[i]**.64
            wet=band(rg.normal(size=m),210,rg.uniform(1700,6800))
            bed[i:i+m]+=.37*vol*wet*np.sin(np.linspace(0,np.pi,m))**1.8
            for j in range(rg.integers(20,108)):
                start=i+int(m*rg.beta(2,4))
                radius=rg.lognormal(-6.37,.83)
                # Minnaert resonator, radiation and thermal losses
                f=min(14500,3.258/max(.00015,radius))
                life=rg.uniform(1.4,5.1)/f**.84
                n=min(N-start,int(life*4*R))
                if n<=0:continue
                a=np.arange(n)/R
                osc=np.sin(2*np.pi*f*a*(1+rg.uniform(.025,.18)*a/life))*np.exp(-a/life)
                bed[start:start+n]+=osc*vol*rg.uniform(.03,.24)*min(1,(1100/f)**.61)
        # transmission through the boat's planked hull
        box=sp.lfilter(*sp.iirpeak(144,4,fs=R),bed)
        for ear in range(2):
            near=(ear*2-1)==side
            out[:,ear]+=np.roll(bed+box*.53,0 if near else 19)*(1 if near else .46)
    out=band(out,76,13000)
    out*=.021/out.std()
    write(Path(__file__).parents[2]/'director'/'wetline.wav',R,out.astype('f'))
if __name__=='__main__':generate()
