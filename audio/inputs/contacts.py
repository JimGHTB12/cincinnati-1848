"""Kentucky cart animation, sole source of contact locations for mesh & water.

Coordinates in metres, seconds in world_contract v1. No frame history or GPU.
"""
import numpy as np
from math import sin, cos, pi, sqrt
X0,Z0=554.,370.65
FX,FZ=.8,-.6
def bed(x,z):
    # Local PCHIP segments from terrain_levee/fields.py around X=560.
    if x<560:
        a=x-410
        bank=410+a*(-.21787439613526569+a*(-.0004720006158431387+a*6.818291190401411e-7))
    else:
        a=x-560
        bank=369+a*(-.31345111535299774+a*(-.0003214642638824317-a*1.5096103225832862e-7))
    return .052*(z-bank)

def smooth(x):
    x=min(1.,max(0.,x))
    return x*x*(3-2*x)

def advance(t,stop,ramp):
    """Integrated linear braking, unit initial speed."""
    q=min(ramp,max(0.,stop-t))
    return stop-ramp*.5 - q*q/(2*ramp) + min(0.,t-stop+ramp)

def travel(t):
    d=advance(t,16.,2.)
    return .91*d+.075*sin(2.03*d)+.083*sin(.86*d)

def paw(t):
    """Near forefoot folds, reaches through the surface and sets down."""
    r=max(0.,min(1.,(t-54.63)/1.04))
    lift=sin(pi*r)**2 if 0<r<1 else 0.
    dx=.128*smooth((r-.24)/.76)-.083*lift+(.141*lift)*sin((r-.47)*pi)
    return dx,.309*lift,.027*lift

def positions(t):
    d=travel(t)
    x,z=X0+FX*d,Z0+FZ*d
    # Four beat lateral sequence LH, LF, RH, RF. Ground anchors remain fixed
    # while weight-bearing, even as the forward speed varies.
    out=[]
    for i,phase in enumerate((.0,.5,.25,.75)):
        side=(1 if i%2 else -1)
        stride=1.51
        p=(d/stride+phase)%1
        u=max(0.,(p-.64)/.36)
        f=smooth((travel(16)-d)/1.3)
        a=(.65 if i<2 else -.68)+f*stride*(.32-p+smooth(u))
        b=side*(.18+.026*sin(pi*u))
        da,dy,db=paw(t) if i==1 else (0.,0.,0.)
        a+=da;b+=db
        xx,zz=x+FX*a-FZ*b,z+FZ*a+FX*b
        out.append((xx,bed(xx,zz)+.19*f*sin(pi*u)**2+dy,zz))
    for b in (-.79,.79):
        xx,zz=x-FX*2.93-FZ*b,z-FZ*2.93+FX*b
        out.append((xx,bed(xx,zz),zz))
    return np.asarray(out)

def contacts(t):
    """[FL,FR,HL,HR,left wheel,right wheel] x [X,Y,Z,dY/dt]."""
    p=positions(t)
    return np.column_stack((p,(positions(t+.0005)-positions(t-.0005))[:,1]*1000)).astype('f')

def carriage(t):
    q=advance(t,4,1.5)-advance(11.5-t,1.5,1.5)+.75
    return 1.22*q+.047*sin(2.1*q)+.12*sin(.77*q)
def hoofbeats():
    """Time, world XYZ, team member, leg of weight transfer on macadam."""
    for team in range(2):
        for leg,p in enumerate((0,.5,.25,.75)):
            phase=p+.137*team
            for k in range(45):
                target=(k-phase)*1.74
                if not 0<target<carriage(60):continue
                lo,hi=0.,60.
                for _ in range(40):
                    m=(lo+hi)/2.
                    if carriage(m)<target:lo=m
                    else:hi=m
                z=-108+(team-.5)*1.12+(.18 if leg%2 else -.18)
                yield (hi,-40+target-carriage(42)+(.65 if leg<2 else -.68)+.32*1.74,11.4+(-z-76)*.065,z,team,leg)
if __name__=='__main__':
    import csv
    with open('hoofbeats.csv','w') as f:
        w=csv.writer(f);w.writerow(['time_s','X','Y','Z','team','leg']);w.writerows(sorted(hoofbeats()))
