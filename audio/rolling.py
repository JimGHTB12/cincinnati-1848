"""Iron fitted to a wooden wheel crossing a spatially fixed stone surface."""
import ctypes as ct
from functools import lru_cache
import numpy as np
from scipy import signal
from scipy.ndimage import gaussian_filter1d
from space import SR,F32,lib,ramp
import sources as s

lib.rim_contact.argtypes=[F32,F32,F32,ct.c_int,*([ct.c_double]*5),F32,F32]
lib.rim_contact.restype=None

# The surface is shared by both axles in a lane. Its longest wavelengths
# are already in the measured hub tape. It supplies only the local texture
# whose scales fall below the footprint of the animation's wheel.
@lru_cache(maxsize=2)
def microprofile(lane):
    rng=np.random.default_rng([1848,31491,lane])
    step=.000112
    n=round(72/step)
    x=np.arange(n)*step-89.
    def texture(width):
        a=gaussian_filter1d(rng.standard_normal(n),width/step)
        return s.unit(a)
    # Effective irregularity after averaging over the width of the tread.
    # Extended patches of grit alternate with polished limestone crowns.
    p=np.interp(x,x[::350],rng.uniform(.34,1.3,len(x[::350])))
    h=(texture(.0023)*33.e-6+texture(.00052)*8.1e-6+texture(.00014)*1.8e-6)*p
    # A sparse population of grains embedded in the seams acts on both rims.
    q=np.zeros(n)
    grains=rng.choice(n,1332,replace=False)
    q[grains]=np.minimum(.00021,rng.lognormal(-9.98,.66,len(grains)))
    return x,h+gaussian_filter1d(q,2.6)*6.5

def roughness(index,t,x,angle,wet):
    px,py=microprofile(index%2)
    base=np.interp(x,px,py)
    # Local ovality and the forge overlap are fixed on the iron tire.
    r=np.random.default_rng([1848,231,index])
    q=np.arange(4096)
    trace=gaussian_filter1d(r.normal(size=len(q)),1.24,mode='wrap')
    rim=np.interp(np.mod(angle/(2*np.pi),1.)*4096,np.arange(4097),np.r_[trace,trace[0]])
    return (base+rim*11.e-6)*(1.-.48*wet)

def dynamics(height,normal,mud,segment=1.31):
    """Nonlinear relative rim motion. Inputs are metres, newtons, wet fraction."""
    height,normal,mud=[np.ascontiguousarray(a,dtype='f') for a in (height,normal,mud)]
    if not (height.shape==normal.shape==mud.shape and height.ndim==1 and len(height)):
        raise ValueError('Expected one scalar per time sample')
    if np.min(normal)<0 or np.min(mud)<0 or np.max(mud)>1:
        raise ValueError('Invalid rim normal load or wet fraction')
    rim=np.empty_like(height)
    bearing=np.empty_like(height)
    lib.rim_contact(height,normal,mud,len(rim),SR,segment,1.32e6,6.85e8,.34,rim,bearing)
    return rim,bearing

def excitation(index,t,x,angle):
    import coach
    tape=coach.ride()
    when,extension,pace,_,_=coach.loads()
    # Reaction at a wheel is weight minus suspension unloading plus the
    # inertia of the unsprung assembly. Constrain outside the 192 Hz tape.
    i=index-8
    contact=gaussian_filter1d(tape[:,1+i],1.68)
    accel=np.gradient(np.gradient(contact))*192**2
    normal=1380+24.5*accel-12400*extension[:,i]-687*pace[:,i]
    normal=np.interp(t,when,np.clip(normal,65,2940),left=1380,right=1380)
    load=coach.rut()['loads'].get(coach.NAMES[index])
    if load:
        wet=ramp((t-load['wet_from_s'])/.18)*ramp((load['wet_until_s']-t)/.22)
    else:wet=np.zeros_like(t)
    height=roughness(index,t,x,angle,wet)
    # Recontact at a measured crest. The same impulse supplies tire and
    # bearing. Separate energy is lost in sliding or a shallow water film.
    dt,w,acc,grade=coach.wheel_events(index)
    rng=np.random.default_rng([1848,912,index])
    for a,weight,jerk,slope in zip(dt,w,acc,grade):
        u=s.times(.033)
        duration=rng.uniform(.0011,.0038)
        for j,g in enumerate(rng.dirichlet([2.2,1.6,.9])):
            delay=0. if j==0 else rng.exponential(.0028)
            z=(u-delay)/duration
            pulse=np.sin(np.pi*np.clip(z,0.,1.))**2
            bump=.000455*g*weight**.79*pulse
            s.add(height,bump*(.41 if coach.wet(coach.NAMES[index],a) else 1.),a)
    return dynamics(height,normal,wet,1.16 if index<10 else 1.39),wet

def pressure(index):
    import coach
    t=s.times(60.)
    q=coach.ground()[:,index,:]
    x=np.interp(t,q[:,0],q[:,1])
    radius=.48 if index<10 else .59
    angle=(x-x[0])/radius+.87*index
    (load,spoke),wet=excitation(index,t,x,angle)
    # Curved iron band. The free-ring frequency tends to n² times the
    # flexural-wave constant. Fastening to a wooden felloe raises low modes.
    n=np.array([3,5,7,9,12,14,17,20,24],float)
    iron=.0097*np.sqrt(183e9/(12*7740.0))/(2*np.pi*radius**2)
    f=np.sqrt((n*(n**2-1)/np.sqrt(n*n+1)*iron)**2+195.**2)
    # A spoke occupies a new position in the contact patch every revolution.
    force=s.band(load,87.,5420)
    hoop=s.modes(np.gradient(force),f,.011*(310/f)**.42,
                 np.array([.13,.2,.4,.58,.68,.72,.5,.36,.22]))
    hub=s.modes(np.gradient(spoke),np.array([91.,147,193,297,482,930,1480])*.52/radius,
               [.024,.011,.017,.013,.010,.006,.005],[.29,.45,.72,.52,.29,.36,.18])
    velocity=np.interp(t,q[:,0],np.gradient(q[:,1])*24)
    moving=np.sqrt(np.clip(velocity/.81,0.,1.3))
    path=s.band(spoke,71.,1550)
    roll=s.band(load,262.,2750)
    # A ring radiates from a short, loaded arc. Much of the opposite
    # side vibration cancels in the far field. The rim, nave and iron
    # contact have different acoustically compact areas.
    wood=s.radiation(s.unit(hub),.165)
    road=s.radiation(s.unit(path),.126)
    iron_arc=s.radiation(s.unit(roll),.074)
    thickness=s.radiation(s.unit(hoop),.059)
    # Round in and out of settlement seams, whose group velocities are
    # fixed by the shared taped profile. Strong recontact excites the
    # ring directly, with the steady part attenuated by the loaded side.
    y=.146*road+.344*wood+(.187-.078*wet)*iron_arc
    y+=(.057+.017*np.cos(angle*12))*thickness*(1-.72*wet)
    return s.band(y*moving,89.,4740)
