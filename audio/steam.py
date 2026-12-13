"""Steam, exhaust passages and stopped whistle cups. No recorded sources."""
import ctypes as ct
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from space import SR,F32,lib,ramp
from weather import PRESSURE
import sources as s

lib.steamcup.argtypes=[F32,F32,F32,F32,F32,ct.c_int,ct.c_double,ct.c_double]
lib.uptake.argtypes=[F32,F32,F32,F32,ct.c_int]
lib.uptake.restype=lib.steamcup.restype=None

def whistle(r,d,bores=(.537,.433,.361)):
    """A valve admits a jet to one or several different-length brass cups.

    Cup lengths, end correction, steam fraction and opening envelope are
    reconstructions. No signal or combination is tied to a named packet.
    """
    t=s.times(d)
    opening=ramp((t-.023)/.177)*ramp((d-t-.129)/.32)
    handle=s.contour(t,[.36,.92,1.,.83,.93,.89,.95,.8,.73,.35])
    p=np.clip(handle*(1+.023*s.wander(r,t,14)+.01*s.wander(r,t,62))*opening,0,1.22)
    # Common pressure fluctuations and individual disturbances of each jet.
    hiss=s.jet(r,t,467,8200)
    breath=s.jet(r,t,127,2180)
    y=(.39*hiss+.25*breath)*np.sqrt(p)*(.83+.2*s.wander(r,t,101))
    temp=369+68*np.sqrt(p)+1.51*s.wander(r,t,8.5)
    for i,L in enumerate(bores):
        radius=.061*(L/.48)**.64
        speed=np.maximum(330.,temp+r.uniform(-3.,4.)+1.5*s.wander(r,t,17))
        delay=SR*2*(L+.56*radius)/speed
        gap=.0116*(L/.48)**.58
        flow=35+172*np.sqrt(p)
        jet_time=SR*gap/(flow*.39)
        vortex=.22*breath+.22*hiss+.72*s.jet(r,t,254,4600)
        onset=r.uniform(.02,.085)
        gate=(p*ramp((t-onset)/.122))**(1.16+.09*i)
        cup=np.zeros(len(t),'f')
        lib.steamcup(cup,gate.astype('f'),vortex.astype('f'),delay.astype('f'),
                     jet_time.astype('f'),len(t),r.uniform(1.07,1.39),r.uniform(-.52,.65))
        y+=float((1.,.72,.54)[i])*cup
    return s.band(y,88,10400)

def crank(d):
    """One nonuniform angular clock shared by the two double-acting engines."""
    t=np.arange(round(d*1000)+1)/1000
    tempo=s.contour(t,[19.1,19.7,21.6,21.85,21.43,22.33,22.1,21.6])
    theta=2*np.pi*np.cumsum(tempo)/(60*1000)
    # A little angular speed ripple as each crank goes through dead center.
    return t,theta+.012*np.sin(4*theta+.47)+.008*np.cos(theta-.19)

def releases(d,side):
    t,angle=crank(d)
    phase=.15+(np.pi/2 if side>0 else 0)
    return np.interp(np.arange(phase,angle[-1],np.pi),angle,t)

def discharge(d,ratio,port,volume):
    """Unsteady emptying of a gas space through a finite valve.

    Integrate mass on a 2 kHz clock, with adiabatic expansion and transition
    from sonic to subsonic outflow. The final displacement of the piston
    continues venting at nearly ambient pressure. SI units.
    """
    t=np.arange(round(d*2000)+1)/2000
    phi=np.minimum(1.,t/d)
    valve=ramp(phi/.131)*ramp((1-phi)/.38)
    ambient=PRESSURE*1000.
    gamma,R,temp=1.30,461.5,409.
    cutoff=(2/(gamma+1))**(gamma/(gamma-1))
    m0=ratio*ambient*volume/(R*temp)
    mass=m0
    flow=np.zeros(len(t))
    velocity=np.zeros(len(t))
    for i,u in enumerate(phi):
        vol=volume*(1-.31*(1-np.cos(np.pi*u)))
        density=mass/vol
        k=max(.12,density*volume/m0)
        temperature=temp*k**(gamma-1)
        p=ambient*ratio*k**gamma
        q=min(1.,max(cutoff,ambient/p))
        speed=(2*gamma/(gamma-1)*R*temperature*(1-q**((gamma-1)/gamma)))**.5
        rate=.76*port*valve[i]*density*q**(1/gamma)*speed
        flow[i]=rate
        velocity[i]=speed
        mass-=rate/2000
    return t,valve,flow,velocity

def cough(r,d,side):
    t=s.times(d)
    pressure=np.zeros(len(t))
    valve=np.zeros(len(t))
    for j,a in enumerate(releases(d,side)):
        span=r.uniform(.651,.824)
        area=(.0132 if side<0 else .0146)*r.uniform(.92,1.09)
        ratio=r.uniform(1.67,2.18)*(1.04 if j%2 else .94)
        ts,gate,flow,velocity=discharge(span,ratio,area,r.uniform(.35,.52))
        u=s.times(span)
        amp=PchipInterpolator(ts,gaussian_filter1d(flow,9.8),extrapolate=True)(u)
        jet=PchipInterpolator(ts,velocity,extrapolate=True)(u)/410.
        g=np.interp(u,ts,gate)
        # Convected pressure fluctuations scale with the exiting mass flux.
        # Superpose large structures in the uptake and the smaller valve jet.
        air=s.jet(r,u,87,538)+.61*s.jet(r,u,439,1670)
        edge=s.jet(r,u,1650,6170)
        body=s.jet(r,u,36,220)
        puff=(air*.82+.36*body+edge*.26*jet)*np.maximum(0.,amp)**.77
        puff*=np.maximum(.13,.92+.15*s.wander(r,u,31)+.14*s.wander(r,u,137))
        s.add(valve,g,a)
        s.add(pressure,puff,a)
    # Positive speed shift while the stack fills with hot steam.
    envelope=np.interp(t,t[::240],gaussian_filter1d(valve[::240],18.))
    speed=394+33*envelope+1.6*s.wander(r,t,3.4)
    delay=2*SR*(9.85+.12*side)/speed
    radiated=np.zeros(len(t),'f')
    lib.uptake(radiated,pressure.astype('f'),valve.astype('f'),delay.astype('f'),len(t))
    return s.band(radiated,68,7310)*ramp(t/1.45)*ramp((d-t)/1.61)
