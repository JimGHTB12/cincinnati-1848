"""Impact of the Embassy messenger on the near water.

The line is the crew solver's 131-point centerline, including the terminal
bight. Flux is integrated per wetted segment, not inferred from screen speed.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from space import SR, ramp
import sources as s
import liquid
import recast

RELEASE=19.64

line=recast.knots
immersion=recast.free_surface

def track(node):
    t,xyz,_=line()
    return lambda u:np.column_stack([np.interp(u,t,v) for v in xyz[:,node].T])

def entries():
    """Linear interpolation of wetting flux, including subsequent lower coils."""
    t,xyz,r,level,ref=immersion()
    end=np.searchsorted(t,23.30)
    y=xyz[:end,:,1]-r-level[:end]
    # The exact bisection result may be less than 1e-10 above/below the plane.
    y[0,ref['sample_node']]=0.
    i,j=np.where((y[:-1]>=0)&(y[1:]<0))
    u=y[i,j]/(y[i,j]-y[i+1,j])
    dt=t[i+1]-t[i]
    time=t[i]+dt*u
    vel=(xyz[i+1,j]-xyz[i,j])/dt[:,None]
    vel[:,1]-=(level[i+1,j]-level[i,j])/dt
    hit=xyz[i,j]+u[:,None]*(xyz[i+1,j]-xyz[i,j])
    hit[:,1]-=r
    ds=np.linalg.norm(np.diff(xyz[:end],axis=1),axis=2)
    length=.5*(np.pad(ds,((0,0),(0,1)))+np.pad(ds,((0,0),(1,0))))
    order=np.argsort(time)
    first=order[0]
    assert j[first]==ref['sample_node'] and abs(time[first]-ref['time_s'])<1e-6
    hit[first]=ref['xyz_m']
    vel[first]=ref['velocity_xyz_m_s']
    return [(time[k],j[k],hit[k],vel[k],length[i[k],j[k]]) for k in order]

def wet_drag(r):
    """Shedding and turbulent drag vary with moving wet perimeter and depth."""
    t,xyz,radius,levels,_=immersion()
    tape=np.loadtxt(recast.table('cast_history.csv'),delimiter=',',skiprows=1)
    end=np.searchsorted(t,23.65)
    dt=t[:end]-t[0]
    u=s.times(dt[-1])
    wet=np.clip((levels[:end]-xyz[:end,:,1]+radius)/(2*radius),0.,1.)
    v=np.gradient(xyz[:end],dt,axis=0)-np.array([-.62,0.,-.029])
    tangent=np.gradient(xyz[:end],axis=1)
    ds=np.linalg.norm(tangent,axis=2)
    tangent/=np.maximum(1e-7,ds[:,:,None])
    speed=np.linalg.norm(v-tangent*(v*tangent).sum(2)[:,:,None],axis=2)
    # Near the top of the river an intermittently exposed span entrains
    # more air than a quietly submerged one. Weight both the wetted width
    # and a narrow band beneath the disturbed surface.
    depth=levels[:end]-xyz[:end,:,1]+radius
    openness=np.exp(-np.maximum(0.,depth-.008)/.037)
    power=(ds*wet*speed**3*openness).sum(1)
    motion=np.sqrt(gaussian_filter1d(power,4.))
    submerged=np.interp(dt+t[0],tape[:,0],tape[:,2],left=0.)
    # The deepest point can be far below a long visible wet strand.
    # Avoid erasing the entire moving surface when just the tip dives.
    gate=ramp((dt-.041)/.078)*(.32+.68*np.exp(-submerged/.124))
    energy=np.interp(u,dt,motion*gate)
    x=energy*(s.hydraulic(r,u,755.,3621.)+.67*s.hydraulic(r,u,1810.,3050.))*(.81+.19*s.wander(r,u,47))
    return t[0],x*ramp((u[-1]-u)/.46)

def closure(r,events,first=False):
    """A short strip of water folds over the hemp, then sheds entrained air.

    Allocate cavity volume along wetted arc, independently of how many
    samples were taken across it. Low Froude number material tends to stay
    connected to air. The leading strip breaks into pockets whose volume
    is bounded by its local displacement. Material roots, diameter and
    speeds are measured. Entrainment efficiency and size law are estimates.
    """
    _,_,radius=line()
    t=s.times(.87)
    air=np.zeros(len(t),'f')
    fronts=np.zeros(len(t),'d')
    runoff=np.zeros(len(t),'d')
    bubbles=[]
    neck=np.zeros_like(air)
    for i,(time,node,p,v,ds) in enumerate(events):
        dt=time-events[0][0]
        vy=max(.06,-v[1])
        fr=vy/np.sqrt(2*9.80665*radius)
        fraction=.32*fr**2/(fr**2+3.8)
        volume=np.pi*radius**2*ds
        allowance=fraction*volume
        inertia=998.*volume*vy**2*.5
        crossing=min(.091,2*radius/vy)
        # A local entrained air sheet detaches in several stages as each
        # side rolls in on itself. Time follows capillary-inertial scale.
        capillary=np.sqrt(998.*radius**3/.073)
        closing=crossing*.78+capillary*r.uniform(.034,.49)
        u=s.times(.56)
        force=(u/closing)**1.22*np.exp(-1.22*u/closing)
        s.add(fronts,inertia*force/closing,dt)
        tau=.24*capillary+r.uniform(.011,.065)
        s.add(runoff,inertia*ramp((u-closing)/tau)*np.exp(-(u-closing)/(tau*1.45))/tau,dt)
        if i==0 and first and allowance>0:
            # The tip has one free end. Form its open neck before the
            # submerged sheet fragments. Count its volume only once.
            rad=min(.224*radius,np.cbrt(.58*allowance*3/(4*np.pi)))
            allowance-=4*np.pi*rad**3/3
            # Measured first crossing plus the capillary time of this neck.
            when=crossing+np.sqrt(998.*rad**3/.073)
            liquid.droplets(r,neck,[(when,rad,1.,1.09)])
        while allowance>2.5e-10:
            # A small number of deeper pockets and a large number of
            # radiating necks. Truncation guarantees a finite air budget.
            limit=np.cbrt(allowance*3/(4*np.pi))
            rad=min(limit,np.clip(r.lognormal(-6.15,.56),.00033,.0060))
            allowance-=4*np.pi*rad**3/3
            we=998.*(vy*.12)**2*(2*rad)/.073
            a=dt+closing*r.uniform(.39,1.4)+r.gamma(1.37,.041)
            # Correlated late releases from one tear, no second rope strike.
            if r.random()<.19:a+=r.gamma(2.3,.047)
            pressure=np.sqrt(we/(we+7.))*np.sqrt(rad/.0021)*r.uniform(.35,.95)
            bubbles.append((a,rad,pressure,r.uniform(1.24,2.81)))
    liquid.droplets(r,air,bubbles)
    top=s.hydraulic(r,t,1143.,4570.,.53,.41)+.58*s.hydraulic(r,t,2730.,7650.,.55,.58)
    lower=s.hydraulic(r,t,595.,2620.,.51,.67)+.89*s.hydraulic(r,t,2030.,3817.,.47,.78)
    top*=np.sqrt(np.maximum(0,fronts))*ramp(t/.017)
    lower*=np.sqrt(np.maximum(0,runoff))*np.maximum(.2,.97+.33*s.wander(r,t,28))
    # Keep onset at the first crossing. The folded water sheet radiates
    # less efficiently at high frequencies than the entrained cavities.
    # The exposed neck radiates directly. Later pockets are heard
    # through a wet sheet. Pressure ratios here are estimates.
    spray=.73*s.unit(air)+.18*s.unit(top)+.38*s.unit(lower)
    if first:
        spray=s.band(spray,195,4130)+.32*s.unit(neck)
    return s.band(spray,194,5560)

def flight(r):
    """Weak unsteady loading from the loop moving across air during free fall."""
    t,xyz,radius=line()
    near=(t>=RELEASE-.03)&(t<=20.80)
    p=xyz[near]
    v=np.gradient(p,axis=0)/np.median(np.diff(t))
    tangent=np.gradient(p,axis=1)
    norm=np.linalg.norm(tangent,axis=2)
    tangent/=np.maximum(1e-6,norm[:,:,None])
    across=np.linalg.norm(v-np.sum(tangent*v,axis=2)[:,:,None]*tangent,axis=2)
    power=np.sum(across**5*norm,axis=1)
    u=s.times(1.09)
    pressure=np.sqrt(np.interp(u+RELEASE,t[near],gaussian_filter1d(power,.0167/np.median(np.diff(t)))))
    pressure/=max(1e-8,pressure.max())
    sheet=s.jet(r,u,122,580)+.37*s.jet(r,u,510,2940)
    return pressure*sheet*ramp(u/.145)*ramp((u[-1]-u)/.057)

def patches(r):
    """Damped gas oscillations and small film collapses at actual re-entries."""
    for j,(start,p,data,energies) in enumerate(recast.bead_packets()):
        t=s.times(data[-1,0]-start+.104)
        y=np.zeros(len(t),'f')
        bubbles=[]
        for (time,x,z,radius,speed),energy in zip(data,energies):
            # Normal kinetic work and Weber number give the size of the
            # active pocket. No new airborne trajectory is invented.
            dt=time-start
            weber=2*998*speed**2*radius/.073
            scale=np.sqrt(energy/1.e-5)
            if weber>4.7:
                pocket=radius*np.clip(.23+.056*np.sqrt(weber),.25,.91)
                bubbles.append((dt+.41*radius/speed,pocket,.371*scale,r.uniform(1.1,3.1)))
            tau=np.clip(radius/speed,.00018,.0034)
            u=s.times(max(.007,7*tau))
            shape=np.exp(-u/(1.47*tau))*ramp(u/(.49*tau))
            s.add(y,shape*scale*s.jet(r,u,880,8980)*.21,dt)
        liquid.droplets(r,y,bubbles)
        # The patch receives its share of the total work. Score.emit
        # normalizes an event by RMS, hence the explicit duration factor.
        level=5.9+10*np.log10(max(1.e-9,energies.sum())/.0027*.5/(len(y)/SR))
        yield 'returning bead patch %02d'%j,s.band(y,364,12900),start,p,level

def clusters():
    """Separate the entering tip from the first descending trailing bight."""
    contacts=entries()
    when=contacts[0][0]
    # The next visibly distinct family is separated by more than 1/12 s.
    # Keep each interval attached to its actual water solve. A stationary
    # mesh probe is valid only for the leading contact of that family.
    leading=[e for e in contacts if e[0]-when<.095]
    rest=[e for e in contacts if e[0]-when>=.095 and e[1]<min(v[1] for v in leading)]
    if not rest:raise ValueError('Need a new measured secondary mesh probe')
    follower=[e for e in rest if e[0]<rest[0][0]+.22]
    # The resolved meniscus has pressure samples at fractional material
    # stations on the first sweep. Integrate by material arc, so a refined
    # sampling grid does not multiply the total displaced water.
    raw=recast.impacts()
    arc=raw[(raw[:,1]>=when-1.e-4)&(raw[:,1]<when+.095)]
    if len(arc)>1:
        ordered=arc[np.argsort(arc[:,0])]
        n=ordered[:,0]
        edges=np.r_[n[0],.5*(n[:-1]+n[1:]),n[-1]]
        widths=np.diff(edges)
        if np.max(n)>130.01 or np.min(n)<0:raise ValueError('Invalid material coordinates')
        nominal=np.interp(n,[v[1] for v in leading[::-1]],[v[4] for v in leading[::-1]])
        weights=nominal*widths
        weights*=sum(v[4] for v in leading)/max(1.e-9,np.sum(weights))
        enriched=[]
        for row,w in zip(ordered,weights):
            if w<=0:continue
            enriched.append((max(when,row[1]),row[0],row[3:6],row[6:9],w))
        if enriched:
            enriched.sort(key=lambda v:v[0])
            # Place the integral on the exact jointly solved first root.
            enriched[0]=(*leading[0][:4],enriched[0][4])
            leading=enriched
    return leading,follower

def cast(r):
    primary,drag=clusters()
    yield 'messenger through palm',s.hand_rope(r,.246),RELEASE-.19,track(0),19.2
    yield 'messenger airborne',flight(r),RELEASE,track(109),16.4
    # Independent random streams preserve the following deck contacts
    # when only the entrainment model is changed.
    for events,label,db,stream in [(primary,'messenger bight enters river',16.4,108),
                                   (drag,'following coils touch surface',9.9,12)]:
        a,node,p,v,_=events[0]
        yield label,closure(np.random.default_rng([18480924,13,stream]),events,first=events is primary),a,p,db
    a,x=wet_drag(r)
    trace=np.loadtxt(recast.table('cast_history.csv'),delimiter=',',skiprows=1)
    def center(u):
        return np.column_stack([np.interp(u,trace[:,0],trace[:,3]),np.full(len(u),.023),
                                np.interp(u,trace[:,0],trace[:,5])])
    yield 'wet messenger dragging downstream',x,a,center,9.6
    yield from patches(r)
