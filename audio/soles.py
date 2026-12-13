"""Layered leather, stone, stance pressure and distant street detail."""
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from space import HERE,SR,ramp
import sources as s

def leather(r,d,pace=1.,body=1.,width=.0064,transfer=.095,stance=None):
    """The heel and ball share a contact budget with short-lived asperities.

    A heel sinks through its compliant stack before force transfers to
    the forefoot. Only a small number of grains emit a separate impulse.
    """
    t=s.times(d)
    area=np.zeros_like(t)
    small=np.zeros_like(t)
    hardness=r.uniform(.57,1.08)
    heel=r.uniform(.41,.8)
    speed=np.clip(pace,.39,1.48)
    # Local curvature spreads reaction time across the sole. A shallow
    # placement engages almost heel and ball together.
    for when,w,patches in [(0.,heel,8),(transfer,1-heel,16)]:
        u=s.times(.052)
        load=r.dirichlet(np.ones(patches)*.81)
        for j,value in enumerate(load):
            a=when+r.gamma(1.63,.0029 if not when else .009) if j else when
            duration=(1. if not when else 1.7)*width*r.uniform(.46,1.74)/np.sqrt(hardness*speed)
            p=np.sin(np.pi*np.minimum(1.,u/duration))**1.64
            s.add(area,p*value*w,a)
            # A scattered heel on grit contacts several submillimetre grains
            # as the leather bends, followed by much quieter return clicks.
            if r.random()<.69:
                z=s.hammer(.011+r.random()*.046,.31*speed,r.uniform(.2e6,.86e7))
                s.add(small,z*(w*value)**.47*r.uniform(.14,.57),a+r.exponential(.007))
    f=r.uniform(.83,1.17,8)*[119.,174.,257.,423.,619.,831.,1200.,1900.]
    f*=body
    pulse=s.modes(area,f,[.014,.011,.013,.009,.007,.006,.005,.004],
                      [.18,.24,.34,.67,.77,.54,.34,.12])
    capsule=s.band(np.gradient(pulse),82.,1420.)
    asperity=s.modes(small,r.uniform(.72,1.25,9)*[319,504,731,1042,1407,1830,2470,3110,4650],
                 [.008,.006,.005,.005,.005,.004,.004,.003,.002],
                 [.42,.76,.78,.87,.66,.73,.45,.51,.29])
    edge=s.band(np.gradient(asperity),256.,4530)
    # Sliding during weight transfer, along a finite, uneven slip trace.
    # Gains come from the actual bilateral transfer when it is available.
    if stance is None:
        rate=ramp(t/.011)*np.exp(-t/r.uniform(.061,.127))
        roll=.31*np.exp(-.5*((t-transfer)/.028)**2)
    else:
        area_load,shear=stance
        rate=np.maximum(0.,np.gradient(gaussian_filter1d(area_load,226))*SR)
        rate=np.sqrt(rate/8.4)*ramp(t/.005)
        roll=np.sqrt(np.maximum(0.,abs(shear)*area_load))*ramp(t/.058)*ramp((d-t)/.23)
    v=rate*.17+roll*.051
    pos=np.cumsum(v)/SR
    profile=np.arange(0,pos[-1]+.000026,.000026)
    slip=np.interp(pos,profile,r.standard_normal(len(profile)))
    brushing=s.band(np.gradient(slip),177,2460)*np.sqrt(v)
    y=(.61*s.peak(capsule)+.19*hardness*s.peak(edge)+
       r.uniform(.11,.25)*s.peak(brushing)+.22*s.peak(s.band(small,174.,3100)))
    return s.band(y,83,5100)*r.uniform(.74,1.18)*speed**.92

def observer(r,heels,tab):
    for a,_,side,x,y,z,transfer,v,force,impulse in heels:
        t=s.times(.488)
        load=np.interp(t+a,tab[:,0],tab[:,1 if side>0 else 2])/725.69
        shear=np.interp(t+a,tab[:,0],tab[:,3])
        width=impulse*np.pi/(2*force)
        dry=leather(r,.488,np.clip(v/.41,.68,1.23),.91,width,transfer,(load,shear))
        level=10.8+18*np.log10(impulse/.87)+r.uniform(-3.1,1.1)
        yield 'observer heel '+('R' if side>0 else 'L'),dry,a,[x,y,z],level

@lru_cache(maxsize=1)
def supplemental():
    table=np.loadtxt(HERE/'inputs/street_contacts.csv',skiprows=1,delimiter=',')
    if len(table)!=36 or not np.all(np.diff(table[:,2])>0):raise ValueError('R2 contact timing')
    return table

@lru_cache(maxsize=1)
def gig():
    with np.load(HERE/'inputs/street_positions.npz') as d:
        t,q,w,r=d['time_s'],d['hoof_xyz_m'],d['axle_xyz_m'],float(d['wheel_radius_m'])
    assert q.shape==(721,4,3) and w.shape==(721,2,3)
    assert np.max(abs(np.diff(t)-1/120))<1e-6
    return t,q,w,r

# Supply enough incoming rolling track for the 96 ms air path, 160 ms
# start taper and the 135 ms overlap. Keep the 46 s hoof contact exact.
GIG_PREROLL=.63

def gig_path(which):
    t,q,w,r=gig()
    positions=q[:,which] if which<4 else w[:,which-4]-[0.,r-.025,0.]
    if which<4:
        # Insert exact continuous touchdown times. Sampling a moving swing
        # at 120 Hz alone misses a landing between two samples by ~0.2 mm.
        contacts=supplemental()
        rows=contacts[(contacts[:,0]==41)&(contacts[:,1]==which)]
        knots=list(t)
        anchors=list(positions)
        for _,_,a,b,*p in rows:
            same=np.where(abs(t-a)<1e-8)[0]
            if len(same):anchors[int(same[0])]=p
            else:knots.append(a);anchors.append(p)
        idx=np.argsort(knots)
        t=np.asarray(knots)[idx]
        positions=np.asarray(anchors)[idx]
    curve=PchipInterpolator(t,positions)
    if which>=4:
        tangent=curve.derivative()(t[0])
        # Horizontal C1 extrapolation. The road grade is much smoother
        # than a tire crest. Continue its local fit without a vertical dive.
        tangent[1]=(positions[24,1]-positions[0,1])/(t[24]-t[0])
        return lambda u:(curve(np.clip(u,t[0],t[-1]))+
                       np.clip(u-t[0],-GIG_PREROLL,0)[:,None]*tangent)
    return lambda u:curve(np.clip(u,t[0],t[-1]))


def supplemental_gestures(r):
    """Screen action on Fourth Street. Remain in original take time."""
    for actor,side,a,b,x,y,z in supplemental():
        if actor==41:continue
        pace=np.clip(.57/(b-a),.43,1.15) if b>0 else .69
        d={38:31.,39:29.,40:27.6}[actor]
        sound=leather(r,.315,pace,r.uniform(.86,1.14),transfer=r.uniform(.064,.121))
        yield 'Fourth Street %d heel %s'%(actor,'R' if side>0 else 'L'),sound,a,[x,y+.025,z],d+r.uniform(-4.,.88)
    t,q,w,radius=gig()
    all_contacts=supplemental()
    for foot in range(4):
        y=np.zeros(round(6.41*SR))
        for _,_,when,*_ in all_contacts[(all_contacts[:,0]==41)&(all_contacts[:,1]==foot)]:
            s.add(y,s.horse(r,foot,2,r.uniform(.29,.49))*r.uniform(.71,.97),when-46)
        yield 'Fourth Street gig foot '+str(foot),y,46.,gig_path(foot),33.2
    for side in (0,1):
        # Reconstruct the angular motion from the observed hub on a 726 mm
        # wheel. The wheel and roadway have different material coordinates.
        hub=w[:,side]
        travel=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(hub[:,[0,2]],axis=0),axis=1))]
        seconds=s.times(6.+GIG_PREROLL)-GIG_PREROLL
        initial_speed=travel[1]*120.
        dist=np.interp(seconds,t-46,travel)+np.minimum(seconds,0)*initial_speed
        surface=np.arange(np.floor(dist[0]/.0007)*.0007,dist[-1]+.0007,.0007)
        load=np.gradient(np.gradient(gaussian_filter1d(hub[:,1],1.93)))*120**2
        roll=np.interp(dist,surface,r.normal(size=len(surface)))
        a=np.interp(seconds,t-46,np.clip(1+load/8,.06,2.7))
        # Incoming unobserved road variation is continuous at the first
        # supplied hub sample. No impact is synthesized before the plant.
        a+=.16*np.tanh(s.wander(r,seconds+GIG_PREROLL,19))*ramp(-seconds/.081)
        a=np.maximum(.045,a)
        y=s.band(np.gradient(roll),88,1680)*a
        axle=s.modes(y,[128.,176.,318.,459.,714.,1270.],
                      [.022,.021,.012,.012,.008,.005],[.18,.35,.48,.51,.31,.17])
        y=.46*s.unit(y)+.41*s.unit(axle)
        y*=ramp((seconds+GIG_PREROLL)/.16)*ramp((6-seconds)/.19)
        yield 'Fourth Street gig tire '+str(side),y,46.-GIG_PREROLL,gig_path(4+side),33.1

@lru_cache(maxsize=1)
def bars():
    with np.load(HERE/'inputs/porter_stance.npz') as table:
        assert np.all(table['side_token']==[-1,1])
        return table['time_s'],table['bar']

def bar_path(column):
    time,xyz=bars()
    curve=PchipInterpolator(time,xyz[:,0 if column==7 else 1])
    return lambda t:curve(np.clip(t,time[0],time[-1]))
