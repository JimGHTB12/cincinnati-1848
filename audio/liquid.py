"""Free surface sounds carried into air from the quiet Kentucky shallows.

The surrounding field is modeled as waves running up a muddy slope. A few
detached air pockets ring at the edge. The submerged foot moves slowly enough
that its sound is primarily rising and collapsing menisci, with late drips.
"""
import numpy as np
from space import lib,ramp
import sources as s

def droplets(r,y,events):
    if events:
        lib.bubbles(y,len(y),s.SR,len(events),np.ascontiguousarray(events,dtype='d'))

def collapse(r,t,volume=.00023):
    """Short, mutually coupled cavity break-up with a finite air-volume budget."""
    bubbles=[]
    y=np.zeros(len(t),'f')
    # A trapped air sheet fragments into a few large voids and many small
    # ones. Pinch-offs within a group share position, scale and the parent
    # event's pressure. The Minnaert solver includes viscous/thermal decay.
    while volume>1.5e-7 and len(bubbles)<1200:
        a=min(r.gamma(1.91,.061),t[-1])
        parent=np.clip(r.lognormal(-5.65,.57),.0017,.0103)
        count=r.integers(3,19)
        scale=r.uniform(.2,.68)
        for k in range(count):
            radius=parent*(1 if k==0 else r.uniform(.13,.85))
            volume-=4*np.pi*radius**3/3
            pressure=scale*(radius/.003)**.28
            bubbles.append((a,radius,pressure,r.uniform(.86,2.47)))
            a+=r.exponential(.0069)
    droplets(r,y,bubbles)
    return s.band(y,167,10000)

def spray(r,t,speed,height,count):
    """A family of droplets leave the surface and return under gravity."""
    y=np.zeros(len(t),'f')
    events=[]
    for _ in range(count):
        z=height*r.uniform(.05,1)
        v=speed*r.uniform(-.5,1.4)
        air_time=(v+np.sqrt(v*v+2*9.80665*z))/9.80665
        delay=r.gamma(1.86,.039)+air_time
        rad=np.clip(r.lognormal(-6.55,.73),.00034,.0071)
        p=r.uniform(.045,.227)*np.sqrt(rad/.002)
        # Neighboring beads of a ligament land only a few ms apart.
        for j in range(r.integers(1,6)):
            events.append((delay+r.exponential(.009),rad*r.uniform(.38,1.2),
                          p*r.uniform(.28,.86),r.uniform(.82,2.19)))
        u=s.times(.027)
        sheet=s.jet(r,u,620,5560)*ramp(u/.002)*np.exp(-u/.005)
        s.add(y,sheet*.24*p,delay)
    droplets(r,y,events)
    return y

def paw(r,velocity):
    rising=velocity[1]>0
    t=s.times(.68 if rising else .93)
    speed=np.linalg.norm(velocity)
    # Surface film breaks away gradually on withdrawal. Reentry pushes
    # roughly one hoof-width of water before the foot settles on the bed.
    passage=np.clip(.116/max(.08,speed),.085,.32)
    time=passage*(.66 if rising else 1.26)
    env=ramp(t/(time*.53))*np.exp(-t/(.54*time))
    front=s.jet(r,t,119,497)+.65*s.jet(r,t,446,1640)+.24*s.jet(r,t,1660,4900)
    drips=spray(r,t,speed*.72,.041 if rising else .073,32 if rising else 69)
    pockets=collapse(r,t,.000036 if rising else .000147)
    tail=ramp(t/.109)*np.exp(-t/.199)
    residue=s.jet(r,t,154,688)+.42*s.jet(r,t,811,3320)
    wet=front*env*(1+.18*s.wander(r,t,87))+.19*tail*residue
    return s.band(.49*s.unit(wet)+.173*s.unit(pockets)+(.38 if rising else .41)*s.unit(drips),124,7800)

def mud(r):
    """Quiet transfer through yielding ground with no hard heel or ring mode."""
    t=s.times(r.uniform(.39,.57))
    load=s.contour(t,[0.,.17,.93,.48,.38,.18,.26,.04,0.])
    grains=s.jet(r,t,182,739)+.28*s.jet(r,t,740,2110)
    pressure=s.jet(r,t,67,299)*ramp(t/.018)*np.exp(-t/.056)
    return .56*pressure+.22*load*grains*(.81+.19*s.wander(r,t,46))
