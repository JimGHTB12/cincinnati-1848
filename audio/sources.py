"""All excitation is generated here. No sampled audio or room responses."""
import numpy as np
from scipy import signal, interpolate
from space import SR,lib,ramp
from weather import SPEED, C

def times(d):
    return np.arange(round(d*SR))/SR

def unit(x):
    return x/(np.sqrt(np.mean(x*x))+1e-10)

def peak(x):
    return x/(np.max(abs(x))+1e-10)

def add(dst,src,when):
    n=round(when*SR)
    i,j=max(0,-n),min(len(src),len(dst)-n)
    if i<j: dst[n+i:n+j]+=src[i:j]

def band(x,l,h,order=2):
    if l==0: sos=signal.butter(order,h,fs=SR,output='sos')
    else: sos=signal.butter(order,[l,h],btype='bandpass',fs=SR,output='sos')
    return signal.sosfilt(sos,x)

def jet(r,t,l,h):
    return unit(band(r.standard_normal(len(t)),l,h))

def wander(r,t,hz):
    nodes=np.arange(-2,int(np.ceil(t[-1]*hz))+3)
    return interpolate.CubicSpline(nodes,r.standard_normal(len(nodes)))(t*hz)

def contour(t,v):
    return interpolate.PchipInterpolator(np.linspace(0,t[-1],len(v)),v)(t)

def modes(x,f,tau,a):
    # Impulse response sin(omega t) exp(-t/tau), driven by arbitrary force.
    y=np.zeros_like(x,dtype=float)
    for freq,decay,amp in zip(f,tau,a):
        radius=np.exp(-1/(SR*decay))
        omega=2*np.pi*freq/SR
        y+=signal.lfilter([0,amp*radius*np.sin(omega)],[1,-2*radius*np.cos(omega),radius**2],x)
    return y

def strike(r,d,kind='oak',scale=1):
    spec={
        'oak':([133,244,362,589,773,1127,1803,2834],[.038,.03,.028,.021,.023,.013,.008,.006]),
        'hoof':([174,263,511,738,1208,1690,2480,3790],[.012,.022,.011,.009,.012,.008,.006,.004]),
        'shoe':([664,1204,1890,2880,4261,6200],[.016,.021,.018,.014,.008,.006]),
        'iron':([437,773,1428,2380,3528,5350],[.045,.078,.039,.021,.026,.015]),
        'slate':([410,645,1294,2201,3667,5150],[.017,.013,.024,.014,.01,.007])}
    f,tau=map(np.array,spec[kind])
    t=times(d)
    force=r.normal(size=len(t))*np.exp(-t/r.uniform(.0004,.0022))
    force[1]+=r.uniform(1,4)
    y=modes(force,f*scale*r.uniform(.91,1.09,len(f)),tau*r.uniform(.45,1.15,len(f)),
            r.uniform(.4,1.4,len(f))*(f/f[0])**-.22)
    return peak(y)+.21*peak(force)

def hammer(mass=24.,speed=1.62,stiffness=1.45e10):
    """Hertz contact force of a rounded iron clapper. Six substeps per sample."""
    x=0.
    v=speed
    pressure=[]
    for i in range(1440):
        force=stiffness*max(0.,x)**1.5
        pressure.append(force)
        v-=force/(mass*SR*6)
        x+=v/(SR*6)
        if x<0:break
    p=np.pad(pressure,(0,-len(pressure)%6)).reshape(-1,6).mean(axis=1)
    return p/p.sum()

def bell(r,prime,d, *,swing=True):
    """Paired bronze shell modes with an impact-driven belfry response.

    Each prime defines one casting. Repeat blows on the same bell use the
    same frequency, doublet separation and modal orientation. The effective
    mass includes the compliance of the casting and its supports.
    """
    mass,k=5.6*(286/prime)**3,2.38e10
    detune,t0,bright=.0097,.897,1.63
    swing_rate=.431*(prime/286)**.5
    alloy=np.random.default_rng(721+int(prime)-286)
    speed=r.uniform(1.53,1.74)
    t=times(d)
    ratios=np.array([.487,1.,1.194,1.507,2.016,2.52,2.685,3.034,3.391,3.612,3.949,4.166,
            4.406,4.723,4.894,5.241,5.641,5.923,6.213,6.827,7.171,7.574,8.025,8.71,9.04,
            9.67,10.19,10.84,11.53,12.28,13.21,14.15,14.7,15.89,17.1,18.62,19.94])
    weight=np.array([.14,.29,.52,.152,.95,.25,.16,.53,.35,.075,.17,.61,
            .15,.17,.13,.32,.24,.075,.19,.23,.34,.18,.29,.27,.21,
            .34,.24,.235,.21,.23,.19,.13,.13,.16,.14,.13,.09])
    # The fundamental and tierce radiate unevenly through the louvres.
    weight[:5]*=[1.37,.85,.73,1.14,.84]
    weight[5:]*=bright
    # The projecting lip radiates strongly at first. The louvre and crown
    # reject energy above the wavelengths of the smaller upper openings.
    # A different local mode orientation is fixed for each casting.
    weight[[5,6,10,11,12,14,15]]*=[1.12,1.3,1.1,.61,1.48,1.7,.84]
    decay=t0*np.array([1.98,1.26,1.91,1.25,1.44,.81,.82,.98,.73,.48,.4,1.22,
            .51,.56,.4,.69,.64,.32,.48,.35,.82,.41,.53,.41,.37,
            .34,.37,.28,.31,.27,.28,.17,.23,.15,.21,.16,.16])
    y=np.zeros(len(t))
    theta=.418*np.sin(2*np.pi*swing_rate*t+.56)*np.exp(-t/4.93) if swing else t*0
    motion=.336*np.sin(theta)
    for i,(q,a,tau) in enumerate(zip(ratios,weight,decay)):
        az=alloy.uniform(-np.pi,np.pi)
        order=2 if i<=1 else 3 if i<4 else int(round(2.36*np.sqrt(q)+.8))
        angle=alloy.uniform(-.18,.18)+az+theta*order
        f=prime*q*(1.+alloy.uniform(-detune,detune))
        split=alloy.uniform(.36,1.2)+f*alloy.uniform(.0012,.00421)
        n=min(round(tau*8.3*SR),len(t))
        u=t[:n]
        # Gate-pattern rotation changes which modal lobes reach an open
        # louvre. A small strain-dependent glide relaxes after impact.
        z=u-motion[:n]/C+.000093*(1.-np.exp(-u/.124))
        # Distributed yielding at the struck soundbow changes modal
        # stiffness briefly. The perturbation is largest on short lobes.
        z=z+.000049*np.cos(az*2.)*(1.-np.exp(-u/(.021+.014*np.sqrt(q))))
        phase=alloy.uniform(.15,2.93)
        y[:n]+=a*np.exp(-u/tau)*(np.cos(az)*np.cos(angle[:n])*np.sin(2*np.pi*f*z+phase)
                 +np.sin(az)*np.sin(angle[:n])*np.sin(2*np.pi*(f+split)*z+phase))
    excite=np.zeros(round(.32*SR))
    for when,v in ((0,1),(.042,.16),(.067,.08),(.125,.057),(.217,.015)):
        add(excite,hammer(mass=mass,speed=v*speed,stiffness=k)*v,when)
    y=signal.oaconvolve(y,excite)[:len(y)]
    u=times(.46)
    # Local flexure and body waves near the strike before the lowest
    # circumferential modes dominate.
    f=np.geomspace(490.,9100.,86)*r.uniform(.972,1.026,86)
    force=hammer(mass,speed,k)
    trans=modes(np.pad(force,[0,len(u)-len(force)]),f,
                  .075*(1017/f)**.43*r.uniform(.39,1.46,len(f)),r.uniform(-.162,.162,len(f)))
    # Flexure in the rim and in the clapper stem are a very short
    # inharmonic burst. The motion is carried by many weak partials rather
    # than a second, sustained, tuned note. Contact pressure launches both.
    local=hammer(.116,.79*speed,.28*k)
    rim_f=alloy.uniform(370.,7640.,146)
    force=np.pad(local,[0,len(u)-len(local)])
    rim=modes(force,rim_f,.064*(1220/rim_f)**.54*alloy.uniform(.39,1.5,len(rim_f)),
              alloy.uniform(-.082,.082,len(rim_f))*np.sqrt(930/rim_f))
    edge=band(np.gradient(rim),516,7570)
    shell=band(trans,290,5700)
    add(y,1.36*shell+1.41*peak(edge)+.058*jet(r,u,1700,7110)*np.exp(-u/.026),0)
    # The wooden yoke and bearing simultaneously take the clapper load.
    # Their recoil leaks through the openings at much lower intensity.
    pressure=np.zeros(len(u))
    add(pressure,hammer(.843,.34*speed,1.54e8),.0031)
    add(pressure,.17*hammer(.217,.29*speed,2.75e8),.066)
    support=modes(pressure,[67,140,197,247,338,422,659,890],
                  [.052,.041,.038,.037,.026,.022,.012,.012],
                  [.15,.28,.36,.43,.62,.58,.42,.31])
    add(y,.59*peak(band(np.gradient(support),95,1590)),0)
    # Rectangular stone and timber chamber with a near louvre. Unfold
    # up to nine bounces. Scattering at the belfry braces adds small,
    # later, decorrelated arrivals to these specular paths.
    ir=np.zeros(round(.59*SR))
    dim=np.array([4.,5.,5.7])
    src=np.array([2.1,2.41,2.62])
    receiver=np.array([.15,2.14,2.45])
    for off in np.ndindex((13,13,13)):
        xyz=np.array(off)-6
        if abs(xyz).sum()>9:continue
        image=dim*(xyz+xyz%2)+(-1.)**xyz*src
        dist=np.linalg.norm(image-receiver)
        path=round((dist-np.linalg.norm(src-receiver))/C*SR)
        ir[path]+=(.65**abs(xyz[:2]).sum()*.725**abs(xyz[2]))*np.linalg.norm(src-receiver)/dist
    for i in range(770):
        z=alloy.gamma(2.6,.0285)+.009
        if z<.56:ir[round(z*SR)]+=alloy.normal()*.047*np.exp(-z/.139)
    return peak(signal.oaconvolve(y,ir)[:len(y)])


def lap(r,d,energy=1):
    """Surface slap, turbulent entrainment sheet, damped bubble population."""
    t=times(d)
    y=np.zeros(len(t),'f')
    events=[]
    swash=0
    while swash<d:
        height=r.lognormal(-.12,.285)*energy
        span=r.uniform(.20,.67)
        a=times(span*2.8)
        onset=r.uniform(.027,.112)
        env=(1-np.exp(-a/onset))*np.exp(-a/(span*.44))
        sheet=jet(r,a,380,4700)*(.65+.23*wander(r,a,42))
        wall=jet(r,a,46,260)*(.83+.21*wander(r,a,21))
        add(y,height*env*(.117*sheet+.068*wall+.144*jet(r,a,230,930)+.019*jet(r,a,2800,11800)),swash)
        for k in range(r.poisson(154*height)):
            rad=np.clip(r.lognormal(-6.52,.69),.00024,.012)
            dt=swash+r.exponential(span*.54)
            events.append((dt,rad,height*r.uniform(.035,.31)*(rad/.002)**.12,r.uniform(1.1,4.2)))
        swash+=r.gamma(2.25,.123)
    e=np.ascontiguousarray(events,dtype='d')
    if len(e): lib.bubbles(y,len(t),SR,len(e),e)
    y+=.037*jet(r,t,110,1610)*np.clip(1+.31*wander(r,t,3),.39,1.43)
    return band(y,119,12500)

def strain(r,d,rope=False):
    # Sliding boundary accumulates tension, releases in stick-slip packets.
    t=times(d)
    v=np.maximum(.01,contour(t,r.uniform(.08,.86,7))+.065*wander(r,t,45))
    f=(34+96*v)*(1.51 if rope else .79)
    idx=np.flatnonzero(np.diff(np.floor(np.cumsum(f)/SR)))
    force=np.zeros(len(t))
    force[idx]=r.uniform(.1,1,len(idx))*np.sign(r.normal(.7,.9,len(idx)))
    force+=r.normal(size=len(t))*.012
    pitches=np.array([109,183,215,326,478,734,1023,1660,2730])*(1.8 if rope else 1)
    y=modes(force,pitches*r.uniform(.87,1.12,len(pitches)),
            [.026,.024,.023,.022,.014,.012,.009,.007,.005],[.56,.65,.6,1,.8,.51,.47,.25,.19])
    return peak(y*np.sin(np.pi*t/d)**.82*v)

def radiation(x,radius):
    """Radiation efficiency of a finite contact patch.

    At ka ≪ 1 the pressure of a baffled piston falls approximately as ka.
    A one-pole impedance approximation gives that slope and a high-frequency
    asymptote of unity. Apply it to velocity, before combining surfaces.
    """
    if radius<=0:raise ValueError('Need a positive radiating radius')
    return signal.sosfilt(signal.butter(1,C/(2*np.pi*radius),btype='highpass',fs=SR,output='sos'),x)

def horse(r,leg,team,speed=.425,impulse=182.,reaction=2070.,wet=False):
    """A shod hoof rolls across two heels and a toe under a finite load.

    The measured/estimated 167 ms impulse budgets the slow compression,
    approach speed supplies the fast elastic collision. The shoe is a
    damped open arch coupled to the hoof wall. The contact count and impact
    strength change with crown, dirt film and the orientation of the shoe.
    """
    t=times(.32)
    hardness=r.uniform(.42,1.04)*(.49 if wet else 1.)
    # Two heels share the first loading. Toe seats on a different tangent
    # plane as the fetlock settles. The time to rotate depends on approach.
    toe=np.clip(.025*(.43/speed)*r.lognormal(.0,.41),.009,.068)
    contact=np.array([0.,r.uniform(.0015,.0105),toe])
    share=r.dirichlet([2.73,1.87,2.27])
    pressure=np.zeros_like(t)
    shell=np.zeros_like(t)
    grain=np.zeros_like(t)
    tapers=r.uniform(.8,1.35,3)
    for j,(a,f) in enumerate(zip(contact,share)):
        u=times(.045)
        # The foot pad and frog load on a longer time-scale than the edge.
        time_width=.0071*tapers[j]*np.sqrt(.4/(speed*hardness))
        foot=np.sin(np.pi*np.minimum(1.,u/time_width))**1.77
        add(shell,foot*np.sqrt(f)*reaction/2070,a)
        # Subdivide the edge impulse between the stones and individual grains.
        splits=r.dirichlet(np.full(r.integers(2,6),1.32))
        for k,w in enumerate(splits):
            mass=r.uniform(.055,.24)
            H=hammer(mass,speed,r.uniform(.93e8,4.4e8)*hardness)
            add(pressure,H*(f*w)**.66,a+(0 if k==0 else r.exponential(.00126)))
        for k in range(r.poisson(14)):
            dt=r.gamma(1.2,.011)
            p=hammer(.002+r.random()*.019,speed*.66,1.2e8)
            add(grain,r.normal()*.11*np.exp(-dt/.028)*p,a+dt)
    scale=(1+.024*team+.017*leg)*r.uniform(.925,1.086)
    shoe=modes(pressure,np.array([501,792,1218,1596,2162,2718,3366,4030,5210])*scale,
            [.010,.011,.009,.008,.006,.005,.006,.004,.004],
            r.uniform(.7,1.3,9)*[.15,.19,.31,.5,.68,.6,.52,.32,.14])
    shoe=band(np.gradient(shoe),420,6420)
    stone=modes(pressure+grain,r.uniform(.72,1.28,9)*[172,241,362,519,781,1290,1720,2420,3450],
                [.019,.014,.009,.011,.008,.008,.005,.004,.003],[.23,.43,.54,.62,.54,.27,.42,.39,.27])
    rock=band(np.gradient(stone),151,3750)
    body=modes(shell,np.array([136.,229,335,501,672,955,1330])*scale,
               [.009,.009,.012,.009,.007,.006,.004],[.25,.36,.48,.61,.56,.44,.31])
    body=band(np.gradient(body),101,1360)
    # Microscopic slip and grit radiation linger under weight. The force
    # clock keeps the whole contact from becoming a succession of sharp taps.
    decay=np.clip(impulse/reaction,.055,.125)
    force=ramp(t/(toe+.011))*np.exp(-t/decay)
    rough=jet(r,t,153,1200)+.28*jet(r,t,1110,3640)
    rub=rough*force*np.clip(.61+.26*wander(r,t,42),.085,1.13)
    # The hoof wall moves at low frequency but has little radiating area.
    # Keep local force intact and apply separate impedances to each surface.
    body_radius=.066+.004*(leg<2)+.003*team
    # The horseshoe and hoof also couple to the full stone through
    # silt. Its slower response fills out the body of the impact.
    hoof=.76*radiation(peak(body),body_radius)+.24*peak(body)
    ground=.78*radiation(peak(rock),.113)+.22*peak(rock)
    rim=radiation(peak(shoe),.058)
    impact=(.49*ground+.188*hardness*rim+.585*hoof*
            np.sqrt(reaction/2060)+.102*peak(band(grain,542,5900)))
    weight=(.54*impulse/182+.46*speed/.424)**.72
    y=weight*(impact+.156*radiation(peak(rub),.091))
    # Energy is radiated across a finite arc. A water film rounds the edge.
    return band(y,86,2560 if wet else 6880)*(.67 if wet else 1.)

def toe_off(r,wet):
    """Fine sliding grit when the foot pivots off its last point of support."""
    t=times(.156)
    release=ramp(t/.057)*ramp((t[-1]-t)/.071)
    q=jet(r,t,357,1240)+.57*jet(r,t,1070,3820)
    x=q*release*np.clip(.82+.37*wander(r,t,97),.1,1.55)
    if wet:x=band(x,214,1560)
    return peak(x)

def wind(r,d,speed=SPEED):
    """Compact dipoles from fluctuating lift on edges of different thickness.

    Advect the smallest separation structures through the effective edge
    width. Large, slow structures mostly generate sub-audible pressure.
    There is no steady pure-tone vortex or wideband microphone noise.
    """
    t=times(d)
    f=np.fft.rfftfreq(len(t),1./SR)
    y=np.zeros_like(t)
    velocity=speed*np.clip(1+.183*wander(r,t,.34)+.057*wander(r,t,1.64),.24,1.65)
    # Each edge has a distribution of scales rather than a blade whistle.
    material=r.uniform(.72,1.47)
    for scale,dipole in [(.0049,.83),(.00127,.79),(.00045,.32),(.00016,.102)]:
        width=scale*material*r.uniform(.84,1.23)
        reduced=f*width/speed
        # Low frequencies cancel on the two faces. Thickness and loss of
        # spatial coherence suppress pressure far above the turnover.
        a=reduced/(.0337+reduced*reduced)**(11/12)
        a/=np.sqrt(1+(reduced/.75)**4)
        local=np.maximum(.04,velocity/speed+.058*wander(r,t,4.3))
        y+=dipole*unit(fft_noise(r,a,len(t)))*local**2.16
    return y

def fft_noise(r,mag,n):
    return np.fft.irfft(np.fft.rfft(r.normal(size=n))*mag,n=n)

def swallow(r,reply=False):
    """A short, unequal pair of voiced or partly unvoiced flight gestures."""
    import ctypes as ct
    from space import F32
    lib.syrinx.argtypes=[F32,F32,F32,F32,F32,ct.c_int,ct.c_double]
    lib.syrinx.restype=None
    y=np.zeros(round(.83*SR))
    gesture=[(.019,.094,[2600,3240,3800,3510,2430],1.),
             (.258,.062,[2220,3110,3000,2260,1700],.62)]
    if reply:gesture=[(.047,.137,[2520,2170,2930,3540,3210,2260,1960],.82)]
    for onset,d,pitch,w in gesture:
        t=times(d)
        u=t/d
        pressure=contour(u,[0.,.35,.77,1.,.82,.41,.23,.0])
        pressure*=np.clip(.92+.17*wander(r,t,81),.32,1.24)
        tension=contour(t,pitch)*(1+.019*wander(r,t,176))
        second=tension*contour(t,r.uniform(.81,1.16,4))
        turbulence=jet(r,t,1550,7160)
        voice=np.zeros(len(t),'f')
        lib.syrinx(voice,*[a.astype('f') for a in (pressure,tension,second,turbulence)],len(t),SR)
        add(y,voice*w,onset)
    return band(y,1480,8370)

def birdpath(index):
    from space import HERE
    tracks=np.loadtxt(HERE/'inputs/swallow_tracks.csv',delimiter=',',skiprows=1)
    times=tracks[:,0]
    points=tracks[:,1:].reshape(len(times),3,3)
    curve=interpolate.PchipInterpolator(times,points[:,index])
    return lambda t:curve(np.clip(t,times[0],times[-1]))

def friction(r,d,material='rope'):
    """Two sliding surfaces. Bursts of stick-slip in a bed of asperity scrape."""
    t=times(d)
    grain={'rope':.72,'wood':.48,'slide':.33}[material]
    envelope=contour(t,r.uniform(.12,1,7))*np.sin(np.pi*t/d)**.65
    pressure=np.clip(1+.39*wander(r,t,18)+.21*wander(r,t,94),.02,2)
    x=pressure*(.37*jet(r,t,220,2800)+.19*jet(r,t,680,7700)+.13*jet(r,t,72,380))
    y=np.zeros_like(x)
    count=max(2,round(d*16))
    for _ in range(count):
        dt=r.uniform(0,d)
        dur=r.uniform(.019,.063)
        a=times(dur)
        f=r.uniform(57,280)*grain
        ph=np.cumsum(f*(1+.17*wander(r,a,70)))/SR
        ix=np.flatnonzero(np.diff(np.floor(ph)))
        force=np.zeros(len(a))
        force[ix]=r.lognormal(-.13,.57,len(ix))
        force+=r.normal(size=len(a))*.035
        y0=modes(force,np.array([172,306,528,703,922,1881,3130])*r.uniform(.83,1.22,7),
                 [.012,.013,.008,.008,.006,.004,.003],[.59,.7,1,.61,.87,.5,.34])
        add(y,peak(y0)*np.sin(np.pi*a/d),dt)
    return envelope*(x*.82+unit(y)*grain+.22*unit(strain(r,d,material!='wood')))

def touch(r,material='wood',size=1):
    """Short contact followed by a finite run of weaker asperity releases."""
    t=times(.22)
    y=np.zeros_like(t)
    fast=material=='brass'
    kind='iron' if fast else 'oak'
    for i in range(4):
        a=times(.08)
        decay=r.uniform(.0015,.0075)
        edge=jet(r,a,380,10500 if fast else 4800)*np.exp(-a/decay)
        body=jet(r,a,125,1200)*np.exp(-a/(decay*2))
        wood=strike(r,.08,kind,size*r.uniform(.82,1.27))*np.exp(-a/.019)
        add(y,(peak(edge)+.52*peak(body)+.53*peak(wood))*.49**i,i*r.uniform(.004,.018))
    return peak(y)

def hydraulic(r,t,center=551.,rate=3660.,width=.56,cluster=.46):
    """A free surface driven by many intermittent, correlated volume fluxes.

    Duration at peak radiation follows sqrt(2)/(2π f). Surface events in
    one breaking pocket share a scale and their times follow a small
    cascade. The flux model is independent of the bubble oscillators.
    """
    import ctypes as ct
    from space import F32,F64
    lib.water_packets.argtypes=[F32,ct.c_int,ct.c_int,ct.c_int,F64]
    lib.water_packets.restype=None
    if len(t)<2:return np.zeros(len(t))
    duration=len(t)/SR
    children=7
    count=r.poisson((duration+.082)*rate/children)+2
    events=np.empty((count,children,4),'d')
    main=r.uniform(-.061,duration+.021,(count,1))
    span=r.uniform(.0017,.015,(count,1))*np.sqrt(691./center)
    events[:,:,0]=main+r.gamma(1.32,1.1,(count,children))*span
    base=r.normal(0.,width*.76,(count,1))
    size=np.clip(base+width*.65*r.normal(size=(count,children)),-1.6,1.7)
    tau=np.clip(np.sqrt(2)/(2*np.pi*center)*np.exp(size),.000038,.00184)
    events[:,:,1]=tau
    orientation=np.where(r.random((count,children))>.5,1.,-1.)
    intensity=np.clip(r.lognormal(-.12,cluster,(count,1)),.117,3.5)
    events[:,:,2]=orientation*intensity*r.uniform(.21,1.,(count,children))*np.exp(-.23*size)
    events[:,:,3]=r.uniform(.84,1.84,(count,children))
    y=np.zeros(len(t),'f')
    lib.water_packets(y,len(y),SR,count*children,events)
    return unit(y)

def ripple(r,d,energy=1,first=None,plank=False):
    """Wave train at uneven plank seams or stones, followed by draining water.

    Intermittent impulses drive a yielding boundary. Clusters of recovering
    free surfaces have common scale within a group. Bubble sizes and
    collapse energies are local to each contact with the bank.
    """
    y=np.zeros(round(d*SR),'f')
    u=times(d)
    lift=np.zeros_like(u)
    runoff=np.zeros_like(u)
    pulses=np.zeros_like(u)
    events=[]
    when=first if first is not None else r.uniform(-.52,.69)
    period=r.uniform(.57,1.21)
    while when<d:
        span=r.uniform(.16,.489)
        height=energy*np.clip(r.lognormal(-.29,.42),.22,1.33)
        t=times(span*3.9)
        q=t/span
        # The face climbs, pauses and breaks away, often in two places.
        lift_curve=ramp(q/r.uniform(.28,.69))*np.exp(-q*1.42)
        drain_curve=ramp((q-.36)/.57)*np.exp(-q*.84)
        add(lift,lift_curve*height,when)
        add(runoff,drain_curve*height,when)
        for i in range(r.integers(2,9)):
            dt=when+r.gamma(2.3,.18*span)
            radius=np.clip(r.lognormal(-6.24,.56),.00054,.0066)
            u0=times(r.uniform(.021,.074))
            p=ramp(u0/.003)*np.exp(-u0/.013)
            add(pulses,p*r.uniform(-1.,1.)*height,dt)
            amount=r.uniform(.26,.62)
            for _ in range(r.poisson(12+12*height)):
                size=np.clip(radius*r.lognormal(-.26,.47),.00029,.0071)
                time=dt+r.exponential(.041)
                events.append((time,size,amount*height*r.uniform(.16,.52)*(size/.003)**.34,
                               r.uniform(1.55,3.27)))
        when+=r.uniform(.14,.42) if r.random()<.29 else period*r.uniform(.67,1.79)
    if events:lib.bubbles(y,len(y),SR,len(events),np.ascontiguousarray(events,dtype='d'))
    # Linearized normal acceleration of a slipping boundary plus tiny
    # capillary ruptures along its uneven wet perimeter.
    body=hydraulic(r,u,344.,2573.,.51,.51)
    sheet=hydraulic(r,u,1144.,4093.,.61,.59)
    if plank:
        # The wet patch is acoustically small. Much of the slow water
        # displacement stays in the river. A capillary sheet still breaks
        # into air as the contact line draws back.
        body=radiation(body,.087)
    pressure=body*lift+sheet*runoff*.54
    pressure+=.41*pulses*hydraulic(r,u,755.,2591.,.72,.66)
    # The receding film has much less head. Capillary collapses and
    # pressure from the lifting face travel together into the air.
    current=hydraulic(r,u,268.,3031.,.46,.29)*np.maximum(.01,.16+.047*wander(r,u,1.31))
    return band(.49*unit(pressure)+.237*unit(y)+(.024 if plank else .104)*unit(current),103,8560)

def vent(r,d,bore=.055):
    """Turbulent pressure at a steam jet, short blow-off pipe and valve flutter."""
    t=times(d)
    pressure=ramp(t/(.065*d))*ramp((d-t)/(.27*d))*np.maximum(.33,1-.27*t/d+.051*wander(r,t,16))
    # Approximate Strouhal peak of large eddies. Fine droplets supply upper hiss.
    f=.21*332/bore
    turbulence=(.48*jet(r,t,.37*f,2.2*f)+.32*jet(r,t,1.6*f,9600)+.16*jet(r,t,.12*f,.52*f))
    y=turbulence*pressure**1.42
    flutter=np.cumsum(2*np.pi*pressure*42)/SR
    y*=1+.093*np.sin(flutter)+.18*wander(r,t,81)
    tail=y
    for i in range(1,5):
        tail=band(tail,0,3700)*(-.37)
        add(y,tail,2*1.17*i/421)
    return y

def horse_breath(r,d):
    """Warm expired air through two moving nostrils and intermittent lip flutter."""
    t=times(d)
    pressure=contour(t,[0,.39,.94,.81,.64,.49,.28,.18,.063,0])
    flow=pressure*(1+.088*wander(r,t,73))
    # One exhalation and two coupled vibrating nasal folds.
    x=np.zeros(len(t))
    for side in (-1,1):
        flutter=np.cumsum(2*np.pi*(21+12*flow+side*.92+1.14*wander(r,t,22))/SR)
        turb=(.74*jet(r,t,110,760)+.28*jet(r,t,745,2620)+.12*jet(r,t,1850,6660))
        x+=turb*flow*(.44+.56*(.5+.5*np.cos(flutter))**2)
    tract=modes(x,[147,324,617,929,1520],[.009,.008,.004,.003,.002],[.43,.54,.84,.61,.43])
    return .73*unit(x)+.27*unit(tract)

def harness(r,d):
    """A few free-swinging small rings against damped leather."""
    y=np.zeros(len(times(d)))
    a=0.
    while a<d:
        t=times(.083)
        force=jet(r,t,1690,11430)*np.exp(-t/.00048)
        x=modes(force,np.array([1972,2621,4011,5155,6663,8172])*r.uniform(.91,1.09,6),
                [.022,.014,.029,.016,.011,.008],[.38,.52,.63,.74,.69,.55])
        add(y,r.uniform(.31,1)*peak(x),a)
        a+=r.uniform(.011,.093)
    return y

def step(r,d=.39):
    """Heel, rolling outsole, toe-off and dislodged mineral grains."""
    t=times(d)
    y=np.zeros_like(t)
    weight=r.uniform(.61,1.05)
    ground=jet(r,t,74,510)
    tread=jet(r,t,466,2400)
    fine=jet(r,t,1220,8800)
    for dt,w,decay in [(0,.88,.024),(r.uniform(.038,.093),1,.037),(r.uniform(.15,.24),.45,.046)]:
        u=np.maximum(0,t-dt)
        env=ramp(u/r.uniform(.0018,.006))*np.exp(-u/decay)
        y+=env*w*(ground*.61+tread*.32+fine*.081)*(1+.26*wander(r,t,150))
        for j in range(r.integers(8,25)):
            a=times(.019)
            click=jet(r,a,510,8550)*np.exp(-a/r.uniform(.0007,.0025))
            add(y,click*w*r.uniform(.034,.145),dt+r.exponential(.039))
    add(y,.11*touch(r,'wood',1.26),.002)
    add(y,.067*touch(r,'wood',.81),.065)
    return band(y*weight,132,4430)

def fabric(r,d):
    """Gust drawing canvas against spars, interleaved with cloth rubbing."""
    t=times(d)
    pressure=contour(t,r.uniform(.1,.83,8))*ramp(t/.08)*ramp((d-t)/.11)
    tension=pressure*(1+.21*wander(r,t,31))
    a=jet(r,t,675,4350)*(.68+.19*wander(r,t,98))+.27*jet(r,t,2240,11300)
    y=tension*a*.15
    for _ in range(r.integers(2,7)):
        u=times(.12)
        flap=jet(r,u,95,510)*np.exp(-u/.034)*ramp(u/.004)
        add(y,flap*r.uniform(.07,.19),r.uniform(0,d))
    return y

def stack_draft(r,d):
    t=times(d)
    rise=np.clip(.67+.15*wander(r,t,1.83)+.14*wander(r,t,.39),.03,1.13)
    fire=jet(r,t,71,460)+.23*jet(r,t,316,1870)
    sparks=np.zeros_like(t)
    for k in range(round(7*d)):
        a=times(.065)
        add(sparks,jet(r,a,620,7900)*np.exp(-a/r.uniform(.003,.024)),r.uniform(0,d))
    return (fire+.49*sparks)*rise

def deck_step(r):
    t=times(.36)
    y=np.zeros_like(t)
    for a,g in [(0,1),(r.uniform(.061,.118),.64),(r.uniform(.18,.26),.21)]:
        add(y,g*.38*touch(r,'wood',r.uniform(.68,1.12)),a)
        add(y,g*.18*strike(r,.18,'oak',r.uniform(.69,.91)),a+.008)
        u=times(.149)
        add(y,g*.44*jet(r,u,163,1755)*ramp(u/.006)*np.exp(-u/.028),a)
    # Flexure of the supported planks is shared by successive footfalls.
    z=modes(y,[74,111,196,238,346],[.055,.043,.033,.029,.028],[.63,.82,.52,.47,.31])
    return .66*unit(band(y,70,2350))+.34*unit(z)

def creak(r,d,hemp=False):
    """A rubbing plank joint or many independently yielding tow fibers."""
    from space import F64
    import ctypes as ct
    lib.slip.argtypes=[F64,F64,F64,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_double,F64]
    lib.slip.restype=None
    t=times(d)
    guide=contour(t,r.uniform(.06,.97,7))*ramp(t/.039)*ramp((d-t)/.104)
    count=8 if hemp else 3
    excitation=np.zeros_like(t)
    for j in range(count):
        mass=r.uniform(.006,.042)
        f=r.uniform(607,1770) if hemp else r.uniform(355,1010)
        stiffness=mass*(2*np.pi*f)**2
        drive=(.008 if hemp else .0035)*guide*r.uniform(.56,1.73)*np.maximum(.015,1+.29*wander(r,t,31))
        normal=stiffness*(.00039 if hemp else .00051)*np.clip(.9+.41*wander(r,t,6),.27,1.65)
        grit=.51*wander(r,t,270)+.21*jet(r,t,275,4010)
        lib.slip(drive,normal,grit,len(t),SR,mass,stiffness,r.uniform(.088,.21),excitation)
    excitation=np.diff(excitation,prepend=0)
    resonances=np.array([88,134,197,269,332,457,719,1114,1708,2347,3339])
    modes_out=modes(excitation,resonances*r.uniform(.92,1.17,11),
                    [.027,.021,.024,.022,.015,.017,.012,.011,.008,.005,.005],
                    [.091,.14,.23,.44,.68,.79,.93,.92,.62,.55,.31])
    grain=jet(r,t,263,3800)+.27*jet(r,t,1200,8300)
    grain*=guide*np.maximum(.06,.91+.42*wander(r,t,94))
    wood=unit(band(modes_out,313,5300))
    y=wood*(.38 if hemp else .66)+unit(grain)*(.6 if hemp else .28)+.23*unit(excitation)
    return band(y,109,6900)*ramp(t/.02)*ramp((d-t)/.066)

def canopy(r,d):
    """Independent bursts of rubbing leaves driven by one drifting eddy."""
    t=times(d)
    wind=np.clip(.26+.13*wander(r,t,.6)+.09*wander(r,t,3),.005,.86)
    y=np.zeros_like(t)
    # Rubbing surfaces and elastic flicks. Each patch is small, irregular and short.
    last=0.
    while last<d:
        pulse=times(r.uniform(.021,.138))
        envelope=np.sin(np.pi*pulse/(pulse[-1]+1/SR))**1.4
        fields=r.uniform(.1,.6)*jet(r,pulse,970,4130)+r.uniform(.17,.65)*jet(r,pulse,2710,13250)
        env=np.maximum(0.,1+.59*wander(r,pulse,r.uniform(80,270)))
        add(y,fields*envelope*env*r.lognormal(-.21,.47),last)
        last+=r.exponential(.0076)
    return y*wind*ramp(t/.29)*ramp((d-t)/.47)

def hand_rope(r,d):
    """Raised strands pass beneath a gripping palm, with uneven load."""
    t=times(d)
    drag=contour(t,[0,.36,.82,.91,.53,.79,.49,.3,0])
    flow=jet(r,t,278,1960)+.51*jet(r,t,1750,7020)
    periodic=np.cumsum(32*(drag+.08)*np.maximum(.1,1+.16*wander(r,t,29)))/SR
    gain=np.clip(1+.22*np.sin(2*np.pi*periodic)+.23*wander(r,t,98),.2,1.84)
    tension=unit(creak(r,d,True))
    return (.047*tension+.83*flow*gain)*drag

def coil(r):
    """First the lower turn and then the loose turns land on boards."""
    t=times(.34)
    y=np.zeros_like(t)
    for j in range(7):
        u=times(.115)
        left=.14*jet(r,u,87,461)+.07*jet(r,u,429,2120)
        edge=left*np.exp(-u/.024)*ramp(u/.002)
        add(y,(edge+.12*strike(r,.115,'oak',.71))*.82**j,j*r.uniform(.011,.029))
    return band(y,93,2570)
