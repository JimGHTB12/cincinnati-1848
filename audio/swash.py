"""Low run-up along the Kentucky mud lip, in the solver's world coordinates."""
from functools import lru_cache
import hashlib,json
import numpy as np
from scipy.ndimage import gaussian_filter1d
from space import HERE, ramp
import sources as s
from liquid import droplets

@lru_cache(maxsize=1)
def data():
    root=HERE/'inputs'
    rec=json.loads((root/'shoreline_120.json').read_text())
    p=root/'shoreline_120.npz'
    if hashlib.sha256(p.read_bytes()).hexdigest()!=rec['sha256'][p.name]:
        raise ValueError('Incompatible swash grid')
    with np.load(p) as q:
        t,x,z=q['t_s'],q['x_m'],q['front_z_m']
        y=q['front_y_m'].astype(float)
        eye=q['eye_m']
        d=np.sqrt((eye[:,0,None]-x)**2+(eye[:,1,None]-y)**2+(eye[:,2,None]-z)**2)
        if np.max(abs(d-q['standoff_m']))>2.e-6:
            raise ValueError('Shoreline support axes or observer have changed')
    assert z.shape==(len(t),len(x))==(961,512)
    assert np.max(abs(np.diff(t)-1/120))<1e-6
    return t,x,z,y

def groups():
    """Integrate each four-metre shoreline interval without quantization ticks."""
    t,x,z,y=data()
    # Suppress connectivity resets before taking time derivatives. The thin
    # films at emergence are continuous even as the last wet grid cell jumps.
    smooth=gaussian_filter1d(z,8.75,axis=0,mode='reflect')
    v=np.gradient(smooth,axis=0)*120
    for i in range(8):
        sl=slice(i*64,(i+1)*64)
        # Cap the unresolved front speed, then compute local kinetic flux.
        flow=np.clip(v[:,sl],-.195,.195)
        positive=np.mean(np.maximum(0.,flow)**3,axis=1)
        negative=np.mean(np.maximum(0.,-flow)**3,axis=1)
        run=gaussian_filter1d(positive,10.5)
        drain=gaussian_filter1d(negative,14.)
        # Stationary mean acoustic center avoids panning jumps as a rivulet
        # appears. Follow the actual swash displacement around that center.
        weight=.000003+np.mean(abs(flow)**3,axis=0)
        p=np.average(smooth[:,sl],axis=1,weights=weight)
        x0=np.average(x[sl],weights=weight)
        h=np.average(y[:,sl],axis=1,weights=weight)
        def path(u,x0=x0,p=p,h=h):
            return np.column_stack((np.full(len(u),x0),np.interp(u,t,h)+.021,
                                    np.interp(u,t,p)))
        yield path,t,run,drain

def sounds(r):
    for path,sample,run,returning in groups():
        start=51.35
        t=s.times(9.32)
        # Even reflection gives continuous short handles outside the sampled take.
        u=8-np.abs((t+start-52)%16-8)+52
        incoming=np.interp(u,sample,run)
        outgoing=np.interp(u,sample,returning)
        turbulence=(incoming+.76*outgoing)
        power=.000003+turbulence
        level=13.8+10*np.log10(power.mean()/.000092)
        # Large eddies at shallow depths are slow. A sparse fraction of
        # the return flow entrains bubbles between pebbles and plant debris.
        flow=.71*s.hydraulic(r,t,321.,2663.)+.58*s.hydraulic(r,t,843.,3437.)+.11*s.hydraulic(r,t,2327.,2255.)
        lip=s.hydraulic(r,t,583.,2061.,.62,.61)+.33*s.hydraulic(r,t,1570.,2747.)
        a=flow*np.sqrt(power)*(.94+.07*s.wander(r,t,4.8))
        b=lip*np.sqrt(.00000054+outgoing)*(.93+.084*s.wander(r,t,16.7))
        y=np.zeros(len(t),'f')
        events=[]
        release=(.38*incoming+outgoing)[::480]
        n=round(153*(power.mean()/.000092)**.38)
        centers=r.choice(len(release),n,p=release/release.sum())*.01
        for c in centers:
            radius=np.clip(r.lognormal(-6.19,.55),.00043,.0075)
            for _ in range(r.integers(3,13)):
                events.append((c+r.exponential(.044),radius*r.uniform(.28,1.35),
                               r.uniform(.08,.36),r.uniform(1.06,2.46)))
        droplets(r,y,events)
        sound=.54*s.unit(a)+.21*s.unit(b)+.233*s.unit(y)
        yield s.band(sound,139,6810),start,path,level
