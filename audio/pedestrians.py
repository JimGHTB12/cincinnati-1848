"""Load and release of individual leather soles on the sloping street.

Gait, speed, turning and pause are supplied by the animation solver. Contact
hardness and the small-scale sole, grit and garment responses are inferred.
"""
from functools import lru_cache
from scipy.interpolate import PchipInterpolator
import numpy as np
from space import HERE, ramp
import sources as s
import soles

@lru_cache(maxsize=1)
def contacts():
    return np.genfromtxt(HERE/'inputs/footfalls.csv',names=True,dtype=None,
                         delimiter=',',encoding='ascii')

def times_for(actor):
    data=contacts()
    return data[data['actor']==actor]

NAMES={31:'Fourth Street woman',32:'Fourth Street man',37:'landing porter'}

def forward(actor):
    return np.array([.194,.0084,-.056]) if actor==37 else np.array([.19,0.,0.])

def anchor(event):
    return np.array([event[k] for k in ('heel_x','heel_y','heel_z')])+[0,.025,0]

def footpath(rows,actor):
    """The heel stays still through loading, then pressure travels toward the toe."""
    t,xyz=[],[]
    for event in rows:
        a,b=event['plant_s'],event['release_s']
        pos=anchor(event)
        t.extend([a,a+.094])
        xyz.extend([pos,pos])
        if b>0:
            # Constraint for a short swing where toe and heel are close in time.
            t.append(b)
            xyz.append(pos+forward(actor))
    curve=PchipInterpolator(t,np.asarray(xyz))
    return lambda u:curve(np.clip(u,t[0],t[-1]))

def plant(r,actor,pace):
    return soles.leather(r,.303,pace,{31:1.14,32:.97,37:.86}[actor],
                         width=r.uniform(.005,.008),transfer=r.uniform(.046,.113))

def peel(r):
    t=s.times(.154)
    pressure=ramp(t/.038)*ramp((.154-t)/.096)
    grit=s.jet(r,t,295,1340)+.57*s.jet(r,t,1470,4000)+.09*s.jet(r,t,3750,7400)
    return s.peak(grit*pressure*np.maximum(.06,1+.35*s.wander(r,t,45)))

def weave(r,t,actor,pace):
    """Yarn intersections slip along the fold as a garment swings past.

    Cloth speed varies across a crease. The slip path is read against a
    textile in distance units so each part naturally slows at the turn.
    Different warp, weft and seam spacings prevent a shared repetition.
    """
    pressure=np.zeros_like(t)
    gauge={31:.00055,32:.00064,37:.00084}[actor]
    phase=t/t[-1]
    for ridge in range(6):
        onset=r.uniform(-.13,.57)
        span=r.uniform(.27,.85)
        slide=np.clip((phase-onset)/span,0.,1.)
        speed=(.22+.42*r.random())*pace*np.sin(np.pi*slide)**2
        speed*=np.maximum(.04,1.+.35*s.wander(r,t,r.uniform(11.,46.)))
        path=np.cumsum(speed)/s.SR
        n=max(12,int(np.ceil(2.4*path[-1]/gauge)))
        # Each raised yarn is one stick/release with a soft pressure
        # recovery on the leeward side. Aperiodic nap sits above the weave.
        spacing=r.uniform(.48,1.52,n)*gauge*r.uniform(.52,1.34)
        grid=np.cumsum(spacing)
        grid-=grid[0]
        crest=np.interp(path,grid,r.lognormal(-.21,.55,n))
        fibers=np.arange(0,path[-1]+.000039,.000039)
        nap=np.interp(path,fibers,r.standard_normal(len(fibers)))
        load=s.contour(t,r.uniform(.081,.92,6))*speed
        pressure+=load*(np.gradient(crest)+.115*np.gradient(nap))
    return s.band(pressure,343,7080)*ramp(t/.031)*ramp((t[-1]-t)/.037)

def gestures(r):
    for actor,label in NAMES.items():
        rows=times_for(actor)
        start=rows[0]['plant_s']-.21
        d=rows[-1]['plant_s']+.57-start
        length=round(d*s.SR)
        fabric=np.zeros(length)
        for side in ('L','R'):
            side_rows=rows[rows['side']==side]
            y=np.zeros(length)
            for event in side_rows:
                a,b,pace=event['plant_s'],event['release_s'],event['energy']
                s.add(y,plant(r,actor,pace),a-start)
                if b>=0:
                    s.add(y,peel(r)*r.uniform(.032,.088)*pace,b-start-.061)
                # A moving hem comes to rest after the leg. No fabric event
                # during the held stance of the pair looking up at the clock.
                h=s.times(r.uniform(.17,.36))
                cloth=weave(r,h,actor,pace)
                s.add(fabric,cloth,a-start+r.uniform(-.102,.06))
            yield label+' sole '+side,y,start,footpath(side_rows,actor),{31:30.85,32:31.8,37:33.7}[actor]
        t=rows['plant_s']
        # Remove the foot separation from the cloth centroid with a local mean.
        q=np.stack([anchor(row) for row in rows])
        q[1:-1]=.25*(q[:-2]+2*q[1:-1]+q[2:])
        q[:,1]+= {31:.49,32:.84,37:.85}[actor]
        curve=PchipInterpolator(t,q)
        def hem(u,t=t,curve=curve):
            return curve(np.clip(u,t[0],t[-1]))
        yield label+' hem',fabric,start,hem,{31:24.6,32:20.7,37:20.9}[actor]

def cues():
    for e in contacts():
        actor=e['actor']
        label=NAMES[actor]
        p=anchor(e)
        yield e['plant_s'],p,label+' heel '+e['side']
        if e['release_s']>=0:
            yield e['release_s'],p+forward(actor),label+' toe lifts '+e['side']

@lru_cache(maxsize=1)
def barrow():
    """Porter's one-wheeled barrow, 120 Hz axle, handle and stand positions."""
    p=np.loadtxt(HERE/'inputs/porter.csv',delimiter=',',skiprows=1)
    if p.shape!=(1441,19) or not np.allclose(np.diff(p[:,0]),1/120.):
        raise ValueError('Porter contact tape is not 30 to 42 seconds at 120 Hz')
    return p

def barrow_track(col,shift=0.):
    if col in (7,10) and shift==0.:return soles.bar_path(col)
    q=barrow()
    points=q[:,col:col+3].copy()
    points[:,1]+=shift
    curve=PchipInterpolator(q[:,0],points)
    return lambda u:curve(np.clip(u,q[0,0],q[-1,0]))

def loading_times():
    u=barrow()
    for column,stop,tag,where in [(3,.99999,'full grip',7),(2,.00001,'stands unload',13),
                                 (1,.000001,'iron wheel rolls',4),(2,.99999,'lift complete',10)]:
        i=np.flatnonzero(u[:,column]>stop)[0]
        a,b=u[i-1:i+1,[0,column]]
        time=a[0]+(b[0]-a[0])*(stop-a[1])/(b[1]-a[1])
        yield time,barrow_track(where)(np.array([time]))[0],'porter '+tag

def barrow_sound(r):
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    q=barrow()
    u=q[:,0]
    t=s.times(12.)
    velocity=np.maximum(0.,np.gradient(q[:,1])*120.)
    height=q[:,5]+.15*q[:,6]-.287
    load=np.gradient(np.gradient(gaussian_filter1d(height,1.51)))*120**2
    # A continuous distance profile preserves scratches when travel halts.
    # Divide by the arc radius to obtain the wheel angle on a rigid tire.
    angle=np.interp(t+30,u,q[:,1])/.287
    v=np.interp(t+30,u,velocity)
    rough_step=.0016
    crown=np.arange(-.01,angle.max()+.01,rough_step)
    track=np.interp(angle,crown,r.standard_normal(len(crown)))
    strip=s.band(np.diff(track,prepend=track[0]),138,4230)
    grit=s.jet(r,t,321,1744)+.28*s.jet(r,t,1300,5640)
    rub=(.65*s.unit(strip)+.53*grit)*v**.83*(.81+.18*s.wander(r,t,21))
    y=np.zeros_like(t)
    indices=find_peaks(load,distance=8,prominence=1.8,height=1.3)[0]
    for i in indices:
        if velocity[i]<.08:continue
        a=s.times(.128)
        tau=r.uniform(.008,.022)
        force=s.jet(r,a,376,3200)*ramp(a/.00082)*np.exp(-a/tau)
        hoop=s.modes(force,[412,715,962,1397,2034,3478],[.012,.013,.011,.009,.006,.004],
                     [.08,.13,.25,.32,.23,.14])
        weight=np.sqrt(min(load[i],16.)/6.4)*velocity[i]
        impact=.13*s.unit(hoop)+.54*s.unit(force)
        s.add(y,weight*impact,u[i]-30)
    yield 'porter iron wheel',s.band(.63*rub+.39*y,135,5220),30.,barrow_track(4,-.274),36.4
    # The cloth and palm slide as the handles take load, followed by small
    # strains in the frame where the stand clears the stone.
    for side,handle,rest in [('right',7,13),('left',10,16)]:
        start=30.83
        x=s.times(1.43)
        grip=np.interp(start+x,u,q[:,3])
        lift=np.interp(start+x,u,q[:,2])
        rate=gaussian_filter1d(np.gradient(grip),145)*s.SR
        y=s.jet(r,x,324,2210)*np.sqrt(np.maximum(rate,0.))
        y+=.35*s.jet(r,x,139,912)*np.sqrt(np.maximum(0.,np.gradient(lift)*s.SR))
        yield 'porter '+side+' handle',y,start,soles.bar_path(handle),21.
        a=s.times(.49)
        roll=np.interp(a+31.14,u,q[:,2])
        friction=s.jet(r,a,341,2310)+.38*s.jet(r,a,1180,4320)
        stress=friction*np.sqrt(np.maximum(0.,np.gradient(roll)*s.SR))*np.exp(-roll/.139)
        yield 'porter '+side+' stand lifts',stress,31.14,barrow_track(rest),29.6

@lru_cache(maxsize=1)
def observer():
    """Observer stance estimate from the animation's camera and ground slope."""
    heels=np.loadtxt(HERE/'inputs/observer_heels.csv',delimiter=',',skiprows=1)
    table=np.loadtxt(HERE/'inputs/observer_pressure.csv',delimiter=',',skiprows=1)
    if len(table)!=3840 or not np.allclose(np.diff(table[:,0]),1/480.):
        raise ValueError('Expected eight seconds of bilateral support at 480 Hz')
    return heels,table

def observer_soles(r):
    yield from soles.observer(r,*observer())
