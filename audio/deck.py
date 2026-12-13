"""Foot and hemp loading of the packet's timber deck.

Coordinate-dependent Euler–Bernoulli bending with radiation from neighbouring
boards. Joist spacing, dressed timber and contact compliance are estimates.
All uncalibrated levels are referred to the source clock in score.py.
"""
import json
import numpy as np
from scipy import signal
import sources as s
from space import SR,ramp,HERE

# #05 reconstructed 77 exposed skins on 18 courses at the upper guard.
# Board thickness is estimated independently of the 220 mm deck structure.
PLAN=json.loads((HERE/'inputs/weather_deck.json').read_text())
BEAMS=PLAN['fastener_pitch']
ORIGIN=PLAN['origin_x']
THICKNESS=.037
COURSES=sorted(set(b['z0'] for b in PLAN['boards']))
BOARDS=[[b for b in PLAN['boards'] if b['z0']==z] for z in COURSES]

def bearing(x,z,lane=0):
    """Pick the loaded plank including a 3.3 mm caulked seam."""
    course=int(np.argmin([max(0.,row[0]['z0']-z,z-row[0]['z1']) for row in BOARDS]))
    course=min(len(COURSES)-1,max(0,course+lane))
    row=BOARDS[course]
    segment=int(np.argmin([max(0.,p['x0']-x,x-p['x1_max']) for p in row]))
    return course,segment,row[segment]

def plank(x,z,lane=0):
    """One board's modes are shared across strikes in the same bay."""
    bay=int(np.floor((x-ORIGIN)/BEAMS))
    strip,segment,b=bearing(x,z,lane)
    wood=np.random.default_rng([1848,1248,strip,segment])
    width=b['width']
    rigidity=wood.uniform(8.7e9,12.1e9)
    rho=wood.uniform(570,734)
    thickness=THICKNESS*wood.uniform(.91,1.035)
    left=ORIGIN+BEAMS*bay
    # Each butt terminates the bending span, including short overlap
    # lengths over the adjoining frame. Scabs bridge very short ends.
    right=min(left+BEAMS,b['x1_max'])
    left=max(b['x0'],left)
    distance=right-left
    if distance<.53:
        distance=BEAMS
        left=ORIGIN+BEAMS*bay
    n=np.arange(1.,10.)
    # omega_n = (n*pi/L)^2 sqrt(EI/rho A) for a simply supported beam.
    beta=np.pi*n/distance
    speed2=thickness*np.sqrt(rigidity/(12*rho))
    # Shear compliance and rotational inertia progressively reduce the
    # Euler–Bernoulli estimate as wavelength approaches the log thickness.
    freq=beta**2*speed2/(2*np.pi*np.sqrt(1+1.25*(beta*thickness)**2))
    phase=np.clip((x-left)/distance,0.,1.)
    shape=np.sin(np.pi*n*phase)
    return freq,shape,rho*thickness*width*distance/2,width,distance

def body_response(force,p,r,load=1.):
    """A moving contact point shares impulse with adjoining deck planks."""
    x,_,z=p
    wet=r.uniform(.3,.91)
    out=np.zeros_like(force)
    # Across the grain, two caulked edges conduct only a part of each load.
    b=bearing(x,z)[2]
    across=np.clip((z-b['z0'])/b['width'],0.,1.)
    for lane,gain in [(0,1.),(-1,.31*(1-across)),(1,.31*across)]:
        f,phi,mass,width,distance=plank(x,z,lane)
        n=np.arange(1,len(f)+1)
        # Flexural damping from the joinery, fibres and load, written as
        # exponential pressure loss. Alternating lobes cancel at long range.
        tau=np.clip(1./(19+10*wet+np.pi*f*(.018+.0021*n+.005*load)),.0017,.039)
        # Two powers of omega for acceleration and one inverse for the
        # mechanical impulse response. Include the finite contact region and
        # cancellation of the positive and negative excursion of the log.
        radiation=(f/(f+138))*.64+.19
        area=width*distance*(np.where(n%2==1,1.,.33)/(n**.91))
        weight=phi*area/mass*f*np.sinc(n*.076/distance)*radiation
        y=s.modes(force,f,tau,weight)
        delay=0 if not lane else width/r.uniform(570,1010)
        s.add(out,y*gain,delay)
    # Vibration distributed into the beam at either end of a log.
    f=np.array([63.,89,112,157,226,312,471,645,871,1201])
    beam=s.modes(force,f*(.97+.014*(round(x/BEAMS)%5)),
         .038*(128/f)**.32,np.array([.048,.077,.098,.17,.23,.29,.25,.31,.22,.18]))
    return s.band(out+.65*beam,72,4280)

def load_curve(r,n,when,mass,speed,hardness,restitution=.47):
    """Compliant layered heel or fibre contact, including rate loss.

    Effective normal stiffness is in N m^-1.5, force in N. Resolve each
    contact at 96 kHz. Work is dissipated while the pad is compressed.
    """
    i0=int(round(when*SR))
    nsteps=min(n-i0,round(.039*SR))
    if nsteps<=0:return np.zeros(n)
    y=np.zeros(n)
    x=0.
    v=speed
    h=.5/SR
    loss=1.5*(1.-restitution)/max(speed,.03)
    for j in range(nsteps):
        f=0.
        for k in (0,1):
            q=hardness*max(x,0.)**1.5*max(0,1+loss*v)
            f+=q*.5
            v-=q*h/mass
            x+=h*v
        y[i0+j]=f
        if x<0.:break
    return y

def rub(r,t,load,wet=.35):
    """Sole and fibres sliding across raised grain under the same force."""
    from scipy.ndimage import gaussian_filter1d
    support=gaussian_filter1d(load[::24],11.)
    support=np.interp(t,t[::24],support)
    support=s.peak(np.maximum(support,0.))
    # Inertial slip arrests on a rough log. Surface height is defined in
    # distance along the log, so the abrasive spectrum falls with speed.
    delay=r.uniform(.011,.094)
    movement=(1.3*support+.26*np.interp(t-delay,t,support,left=0.))*r.uniform(.021,.145)
    movement+=r.uniform(.021,.18)*ramp((t-delay)/.024)*np.exp(-np.maximum(t-delay,0.)/.047)
    x=np.cumsum(movement)/SR
    g=np.zeros_like(t)
    for size,amp in [(.00019,.41),(.000057,.28),(.000013,.078)]:
        z=np.arange(0,x[-1]+size,size)
        g+=amp*np.interp(x,z,r.standard_normal(len(z)))
    shear=np.gradient(g)*np.sqrt(np.maximum(0.,movement))
    return s.band(shear,144,7460*(1.-.31*wet))*ramp((t[-1]-t)/.018)

def step(r,p,index=0,who='observer'):
    """One foot rolls from the edge of the heel to the ball of the foot."""
    crew=who!='observer'
    t=s.times(.45)
    # Feet and their shoe leather differ, even on the same log.
    side=1 if index%2==0 else -1
    v=(.344 if crew else .281)*r.lognormal(.0,.19)*(1+.076*side)
    k=(7.4e7 if crew else 3.8e7)*r.lognormal(0,.47)
    mass=(2.4 if crew else 1.83)*r.uniform(.79,1.23)
    pivot=r.uniform(.042,.13) if crew else r.uniform(.073,.143)
    fore=r.uniform(.37,1.16)
    primary=load_curve(r,len(t),0,mass,v,k)
    toe=load_curve(r,len(t),pivot,mass*1.67,v*fore*.52,k*.39)
    # Smooth compression of the pad and shell, with a sharp fractional
    # seating transient when one or two heel nails reach the log.
    exc=np.zeros_like(t)
    for u,force in [(0,primary),(pivot,toe)]:
        for i in range(r.poisson(2.4 if crew else .84)):
            slip=u+r.uniform(0,.0067)
            pulse=s.hammer(r.uniform(.004,.029),v,3.4e8)
            s.add(exc,pulse*force.sum()*r.uniform(.00072,.0063),slip)
    x,y,z=p
    # Guard below the upper deck. The exact upper-board lookup applies
    # only to the crew and the observer on the reconstructed weather deck.
    if who=='guard':
        return s.band(s.modes(primary+toe+exc,[107,187,268,451,738,1477],
                      [.032,.019,.014,.013,.009,.005],[.13,.23,.46,.54,.55,.43]),99,3180)
    pad=body_response(primary+exc,p,r)
    pad+=body_response(toe,[x+.19,y,z+side*.038],r,.65)
    rubs=rub(r,t,primary+toe)
    # Linear flexure can be felt through the shoe for much longer than
    # the initial heel collision. While the weight pivots a waxed sole
    # shears against the battens' rough surface.
    spread=r.uniform(.058,.13)
    load_share=r.uniform(.53,.9)
    onset=r.uniform(.009,.025)
    port=ramp((t-onset)/.032)*np.exp(-np.maximum(0,t-onset)/spread)
    port+=load_share*ramp((t-pivot)/.014)*np.exp(-np.maximum(0,t-pivot)/(.67*spread))
    port*=np.clip(1.+.21*s.wander(r,t,131)+.22*s.wander(r,t,67),.13,1.6)
    port*=ramp((t[-1]-t)/.074)
    grain=s.jet(r,t,140,1450)+.43*s.jet(r,t,1072,4750)
    leather=port*grain
    # A minority of strokes scuff on push-off. There is no third heel hit.
    if r.random()<(.42 if crew else .26):
        u=s.times(.139)
        slip=s.jet(r,u,371,3770)*ramp(u/.015)*np.exp(-u/r.uniform(.014,.058))
        s.add(leather,r.uniform(.12,.49)*slip,r.uniform(.136,.28))
    nails=s.band(exc,708,6390)
    # Radiation increases with frequency up to the incident-contact cutoff.
    board=s.peak(pad)+.48*s.peak(s.band(np.gradient(pad),173,2940))
    direct=s.peak(s.band(np.gradient(primary+toe),119,2580))
    impact=(.47 if crew else .57)*board+.142*direct
    scuff=r.uniform(.037,.213) if crew else r.uniform(.047,.19)
    return s.band(impact+scuff*s.peak(rubs)+r.uniform(.017,.102)*s.peak(nails)
                  +r.uniform(.102,.23)*s.peak(leather),63,6770)

def falling_coil(r,p,settling=False):
    """The end of a soft rope seats first, followed by displaced loose turns."""
    t=s.times(.379)
    force=np.zeros_like(t)
    delay=0.
    turn=0.
    for j in range(6 if settling else 11):
        turn+=r.uniform(.64,1.26)
        mass=r.uniform(.082,.261)
        v=r.uniform(.23,.48) if settling else r.uniform(.55,1.02)
        k=r.uniform(1.2e6,5.2e6)
        force+=load_curve(r,len(t),delay,mass,v,k,.19)*np.exp(-turn/7)
        delay+=r.gamma(2,.0069)
    support=body_response(force,p,r,1.32)
    fibres=rub(r,t,force,.72)
    return (.53*s.unit(support)+(.75 if settling else .48)*s.unit(fibres))*ramp((t[-1]-t)/.073)

def swab_position(t):
    """#46 two loaded strokes on the planted Gen Worth, without a step."""
    x=np.full_like(t,2.60,dtype=float)
    for a,b,c,d,span in [(16.98,17.57,17.71,18.39,.62),(18.41,18.92,19.04,19.61,.38)]:
        x+=span*ramp((t-a)/(b-a))*ramp((d-t)/(d-c))
    z=18.54+.08*(x-2.60)/.62
    return np.column_stack((x,np.full(len(x),1.675),z))

def swab(r):
    t=s.times(2.74)
    x=swab_position(t+16.98)[:,0]
    v=np.abs(np.gradient(x)*SR)
    # Fibre ends dragged over boards at a shared surface coordinate.
    y=np.zeros_like(t)
    for _ in range(18):
        step=r.uniform(.00034,.0023)
        grid=np.arange(2.56,3.27,step)
        grain=np.interp(x+r.uniform(-.018,.018),grid,r.normal(size=len(grid)))
        y+=np.gradient(grain)*r.uniform(.4,1.)
    wet=s.band(y*np.sqrt(v),224,4490)
    return wet*ramp(t/.06)*ramp((t[-1]-t)/.126)
