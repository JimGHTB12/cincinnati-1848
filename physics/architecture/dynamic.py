"""Four minute-indexed dials, the cloth, and a driven focusing rack. Time in seconds since 13:55 local mean time.
Stand-alone, with no path manipulation or dependencies on generator modules.
"""
import numpy as np
from math import pi,cos,sin,floor
CLOCK=(-183.11, 51.07, -571.5)
SCALE=.7
def hands(t:float):
    # The minute hand indexes at the minute, with a short eased travel.
    mins=floor(t/60);u=np.clip((t%60-59.5)*2,0.,1.)
    minutes=115+mins+u*u*(3-2*u)
    v=[];f=[];colors=[];kinds=[]
    for face in range(4):
        a=face*pi/2
        for j,theta in enumerate([minutes*pi/360,minutes*pi/30]):
            h=[.99,1.515][j];r=[.085,.057][j]
            outline=[(-r,-.225),(0,-.33),(r,-.225),(r,h*.61),(r*1.81,h*.72),(0,h),(-r*1.81,h*.72),(-r,h*.61)]
            # Convex tip, shank, counterweight. Separate, gilded edge.
            for layer in range(2):
                start=len(v)
                for z in [3.162+j*.078+layer*.023,3.184+j*.078+layer*.023]:
                    for x,y in outline:
                        if layer:x*=.79;y*=.97
                        X=x*cos(theta)+y*sin(theta);Y=y*cos(theta)-x*sin(theta)
                        v.append([CLOCK[0]+X*cos(a)+z*sin(a),CLOCK[1]+Y,CLOCK[2]+z*cos(a)-X*sin(a)])
                for tri in [(0,1,2),(0,2,3),(0,3,7),(7,3,5),(7,5,6),(3,4,5)]:
                    f.append([start+i for i in tri[::-1]])
                    f.append([start+8+i for i in tri])
                for i in range(8):
                    n=(i+1)%8;f.extend([(start+i,start+n,start+n+8),(start+i,start+n+8,start+i+8)])
                colors.extend([(207,151,64) if not layer else (28,26,22)]*28)
                kinds.extend([12 if not layer else 5]*28)
    return dict(vertices=((np.asarray(v)-CLOCK)*SCALE+CLOCK).astype('f'),faces=np.asarray(f,'i'),colors=np.asarray(colors,'u1'),kinds=np.asarray(kinds,'u1'))

from functools import lru_cache
from pathlib import Path

@lru_cache(None)
def _rest():
    with np.load(Path(__file__).with_name('cloth_rest.npz')) as raw:
        cloth=dict(raw)
    origin=np.array([291.1,20,510.6])
    basis=BARREL@np.diag([-1.,1.,-1.])
    local=(cloth['vertices'].astype('d')-origin)@basis
    x,y,z=local.T.copy()
    # A hem turned twice has line mass and a longer free path than
    # the wool pinned on the rear log. Creases concentrate beneath
    # each gathered corner and broaden away from the seam. Use the
    # same local volume map on the seam, binding and cut fibres.
    def ease(t):
        t=np.clip(t,0,1)
        return t*t*(3.-2.*t)
    a=ease((abs(x)-.121)/.068)
    h=np.maximum(0,.132-y)
    edge=np.exp(-((z-.327)/.086)**2)
    free=ease((h+.009)/.125)*a
    sgn=np.sign(x)
    crease=(z-.318+.062*h)*61.+1.88*np.sin(10.*h+sgn)+.6*sgn
    fold=(.011*np.sin(crease)+.0036*np.cos(2.32*crease+.9)
          +.003*np.cos(126*z-79*h+2.4*np.sin(4*crease)))
    local[:,0]+=sgn*free*(.0036+edge*.0062+fold)
    local[:,1]-=a*(.0041+.0089*edge)*ease(h/.153)+.0026*edge*np.sin(53*x+1.5)*a
    local[:,2]+=free*edge*(-.029+.014*np.sin(29*h+.7*sgn)+.0054*np.sin(61*h+sgn))
    cloth['vertices']=(origin+local@basis.T).astype('f')
    X,Y,Z=(cloth['vertices'].astype('d')-origin).T
    # A damped strip suspension on the rear standard, with two effective
    # lengths on the portions hanging over and beyond the top edge.
    # The mean deflection belongs to the resting drape. Only transient
    # gust pressures about this equilibrium are integrated here.
    length=np.clip(.512+.251*(Z-.32),.46,.69)
    h=np.maximum(0,.116-Y)
    free=np.clip(h/length,0,1.1)
    # Smooth turn-on at the clamped bearing. An approx 410 g/m² wool,
    # light north wind (world +Z) and oblique incidence on the sides.
    fixed=np.clip(h/.122,0,1)
    fixed=fixed**2*(3-2*fixed)
    omega=np.sqrt(1.5*9.80665/length)
    pressure=1.224*1.12**2*.54
    drag=.43+.19*np.sin(Z*14.2+X*2.4)
    waves=[]
    for hz,gust,offset in [(.242,.37,.33),(.519,.23,1.21),(.873,.178,-.86),(1.71,.093,1.55)]:
        w=2*pi*hz
        # Steady driven solution to y'' + 2*zeta*w0*y' + w0²*y
        # = pressure harmonic / areal density. The phase delay across the
        # fabric follows the advected flow. A second ripple travels downward.
        delay=(Z-.42)/1.12 + h*.28
        osc=(omega**2-w*w+2j*.31*omega*w)
        driven=(pressure*drag*gust/.41)*np.exp(1j*(offset-w*delay))/osc
        along=driven*free*fixed*(1.+.43*edge)
        lateral=along*(.261*np.cos(6.2*Z)-.38*np.sign(X))+.22j*along
        up=along*(.118+.193*free)+.041j*along
        coeff=np.stack((lateral,up,along),axis=-1)
        waves.append((w,coeff.real.astype('f'),coeff.imag.astype('f')))
    return cloth,waves

# Coordinates in the optical frame. Z points from the plate towards the city.
YAW=.469
BARREL=np.array([[-cos(YAW),0,-sin(YAW)],[0,1,0],[sin(YAW),0,-cos(YAW)]])
FLANGE=np.array([291.1,20.,510.6])-BARREL[:,2]*.083
PIN_TILT=.142
PIN_LOCAL=np.array([[cos(PIN_TILT),-sin(PIN_TILT),0],
                    [sin(PIN_TILT),cos(PIN_TILT),0],[0,0,1]])
PIN_CENTRE=PIN_LOCAL@[.0738,-.0591,.0594]
PITCH=.00197
RADIUS=11*PITCH/(2*pi)

def rack(t):
    u=min(max((t-1.26)/.30,0.),1.)
    angle=-.463*(u*u*(3.-2*u))
    return angle,angle*RADIUS

def pose(t):
    angle,d=rack(t)
    a,b=cos(angle),sin(angle)
    wheel=BARREL@PIN_LOCAL@np.array([[1,0,0],[0,a,-b],[0,b,a]])@PIN_LOCAL.T
    return wheel,FLANGE+BARREL@PIN_CENTRE-wheel@PIN_CENTRE,FLANGE+d*BARREL[:,2]

@lru_cache(None)
def _fixed():
    # Static connectivity and intrinsic pigment are shared at every
    # shutter sample, including those resolving the pinch itself.
    data,_=_rest()
    dial=hands(0.)
    pieces=[dial,data]
    for label in ('wheel','slide'):
        pieces.append({key:data[label+'_'+key] for key in ('vertices','faces','colors','kinds','normals')})
    offsets=np.cumsum([0]+[len(row['vertices']) for row in pieces])
    v=np.empty((offsets[-1],3),'f')
    n=np.zeros_like(v)
    n[offsets[1]:offsets[2]]=data['normals']
    static=dict(faces=np.concatenate([row['faces']+np.int32(i) for row,i in zip(pieces,offsets)]),
                colors=np.vstack([row['colors'] for row in pieces]),
                kinds=np.concatenate([row['kinds'] for row in pieces]))
    return static,offsets,n

@lru_cache(2)
def _drive(t):
    data,_=_rest()
    wheel,pivot,slide=pose(t)
    return ((np.einsum('ij,kj->ki',wheel,data['wheel_vertices'])+pivot).astype('f'),
            np.einsum('ij,kj->ki',wheel,data['wheel_normals']).astype('f'),
            (np.einsum('ij,kj->ki',BARREL,data['slide_vertices'])+slide).astype('f'))

@lru_cache(None)
def _glass_normals():
    data,_=_rest()
    return np.einsum('ij,kj->ki',BARREL,data['slide_normals']).astype('f')

def frame(t:float):
    """Arbitrary time, including subframe samples. No retained time state."""
    dial=hands(t)
    cloth,waves=_rest()
    rest=cloth['vertices']
    delta=np.zeros_like(rest)
    for w,a,b in waves:
        delta+=np.float32(cos(w*t))*a-np.float32(sin(w*t))*b
    v=rest+delta
    # Reconstruct smooth cloth normals on the same deformed warp/weft
    # samples. Unsmoothed stitches and fibres use geometric normals.
    normals=cloth['normals'].copy()
    n=255*196
    # Differentiate before adding the 510m origin in float32.
    grid=((rest[:n]-rest[0])+delta[:n]).reshape(255,196,3)
    dv,du=np.gradient(grid,axis=(0,1))
    crossed=np.cross(du,dv).reshape(-1,3)
    normals[:n]=crossed/np.maximum(1.e-20,np.linalg.norm(crossed,axis=1,keepdims=True))
    static,(i,j,k,l,n),_= _fixed()
    wheel,turn,slide=_drive(min(1.56,max(1.26,t)))
    return dict(**static,vertices=np.vstack((dial['vertices'],v,wheel,slide)),
                normals=np.vstack((np.zeros_like(dial['vertices']),normals,turn,_glass_normals())))
