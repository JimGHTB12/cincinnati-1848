"""Driven vibration of four iron tires on timber wheels and an unsprung axle.

Source geometry is the animation team's export. Horizontal and vertical wheel
motion and stance positions are all independent for the four wheels and eight
hooves. Temporal details of contacts between samples remain a hypothesis.
"""
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy import signal
from space import SR,HERE,D
import sources as s

NAMES=('near_FL','near_FR','near_HL','near_HR','far_FL','far_FR','far_HL','far_HR',
 'wheel_FL','wheel_FR','wheel_HL','wheel_HR')

@lru_cache(maxsize=1)
def ground():
 path=HERE/'inputs/ground_contacts.csv'
 table=np.loadtxt(path,delimiter=',',skiprows=1,usecols=(0,2,3,4,5))
 scale=table.reshape(-1,len(NAMES),5)
 labels=np.loadtxt(path,dtype=str,delimiter=',',skiprows=1,usecols=(1,)).reshape(-1,len(NAMES))
 assert np.all(labels==np.asarray(NAMES)[None,:])
 assert np.max(abs(scale[:,:,0]-np.arange(1440)[:,None]/24))<1e-6
 return scale

@lru_cache(maxsize=12)
def track(index):
 q=ground()[:,index,:]
 curve=PchipInterpolator(q[:,0],q[:,1:4])
 def position(t):
 return curve(np.clip(t,q[0,0],q[-1,0]))
 return position

def contacts():
 # Continuous touchdown timing from the same gait as the animation. Use
 # the first visible supported sample because the foot stays planted.
 data=np.loadtxt(HERE/'inputs/hoofbeats.csv',delimiter=',',skiprows=1)
 part=(4*data[:,4]+data[:,5]).astype(int)
 frame=np.ceil(data[:,0]*24).astype(int)
 planting=ground()[frame,part]
 assert np.all(planting[:,4]<.0001)
 data[:,1:4]=planting[:,1:4]
 return data

@lru_cache(maxsize=4)
def wheel_events(index):
 """Acceleration maxima, refined in continuous time, at one wheel.

 In the occupied part of the road use the 192 Hz hub solver. Elsewhere
 the 24 Hz height track only constrains changes between consecutive
 positions. A positive impulse marks a joint's *exit*, where the tire is
 loaded again. The falling edge is quieter as it releases that force.
 """
 from scipy.ndimage import gaussian_filter1d
 from scipy.interpolate import CubicSpline
 q=ground()[:,index]
 hi=ride()
 t=np.arange(192*60)/192.
 hub=CubicSpline(q[:,0],q[:,2]-13.48)(np.minimum(t,q[-1,0]))
 mask=(t>=hi[0,0])&(t<=hi[-1,0])
 # The published hub ordinates already incorporate road geometry.
 fade=s.ramp((t[mask]-35)/.14)*s.ramp((51-t[mask])/.14)
 offset=np.median(hub[mask]-hi[:,index-7])
 hub[mask]+=(hi[:,index-7]+offset-hub[mask])*fade
 v=np.gradient(gaussian_filter1d(hub,1.6))*192.
 acceleration=np.gradient(v)*192.
 maxima=signal.find_peaks(acceleration,distance=10,height=2.25,prominence=1.9)[0]
 maxima=maxima[(maxima>4)&(maxima<len(t)-5)]
 l,c,h=acceleration[maxima-1],acceleration[maxima],acceleration[maxima+1]
 frac=.5*(l-h)/(l+h-2*c)
 a=(maxima+np.clip(frac,-.5,.5))/192.
 dv=np.maximum(0.,v[maxima+3]-v[maxima-3])
 # A horizontal slide onto a tilted stone scrubs more than a vertical
 # rebound. Soft mud at the rut attenuates the metal edge.
 grade=np.interp(a,q[:,0],np.gradient(q[:,2])/np.maximum(.004,np.gradient(q[:,1])))
 energy=np.sqrt(np.maximum(.0,dv*.92+.035*np.abs(grade)))*np.minimum(1.4,c/7)**.72
 return a,energy,c,grade

def roll(r,index):
 from rolling import pressure
 return pressure(index)

@lru_cache(maxsize=1)
def rut():
 import json
 return json.loads((HERE/'inputs/rut_stats.json').read_text())

def wet(name,t):
 load=rut()['loads'].get(name)
 return bool(load and load['wet_from_s']<=t<=load['wet_until_s'])

def wash(r,name):
 """Local bow waves and air entrainment from the measured shallow rut.

 Contact wetting, renewal and release are different parts of the event.
 Front and rear use their own real depth and hub acceleration traces.
 """
 from space import lib,ramp
 from scipy.ndimage import gaussian_filter1d
 loads=rut()['loads']
 index=NAMES.index(name)
 event=loads[name]
 a,b=event['wet_from_s'],event['wet_until_s']
 t=s.times(b-a+.31)
 y=np.zeros(len(t),'f')
 q=track(index)(t+a)
 depth=np.clip(rut()['stage_m']-q[:,1],0,event['max_depth_m'])
 # Tire overlap follows a circular segment. At a fixed relative speed,
 # local renewal is proportional to submergence to the 3/2 power.
 wet=depth/event['max_depth_m']
 enter=np.maximum(0.,np.gradient(wet)*SR)
 leave=np.maximum(0.,-np.gradient(wet)*SR)
 if index<8:
 power=enter*.073+leave*.035
 power+=.034*wet
 else:
 u=np.maximum(0.,np.gradient(q[:,0])*SR)
 power=wet**1.5*u**1.2*(.31 if index==8 else .23)
 power+=.149*enter+.064*leave
 strikes,energy,_,_=wheel_events(index)
 z=s.times(.224)
 for when,level in zip(strikes,energy):
 if a<=when<b:
 impulse=ramp(z/.013)*np.exp(-z/.064)
 s.add(power,impulse*level*1.37,when-a)
 envelope=np.sqrt(gaussian_filter1d(power[::96],11.,mode='nearest'))
 envelope=np.interp(t,t[::96],envelope)*ramp(t/.027)*ramp((b-a+.13-t)/.154)
 # Drops shed in families. Ramps and the observed depth field move their
 # density with the rim. The rear breaks an already disturbed surface.
 count=round(rut()['drops']*event['max_displaced_l']/sum(e['max_displaced_l'] for e in loads.values()))
 chance=envelope**2
 centers=r.choice(t,max(3,round(count/5)),p=chance/chance.sum())
 bubbles=[]
 for j in range(count):
 c=centers[j%len(centers)]
 rad=np.clip(r.lognormal(-6.39 if index==10 else -6.57,.67),.00026,.0067)
 delay=c+r.gamma(1.8,.022)+r.exponential(.016)
 amp=r.uniform(.047,.15)*np.sqrt(rad/.002)
 bubbles.append([delay,rad,amp,r.uniform(1.1,3.47)])
 if j%3==0:
 u=s.times(.061)
 mist=s.jet(r,u,614,5360)*ramp(u/.0019)*np.exp(-u/.009)
 s.add(y,amp*.29*mist,delay)
 lib.bubbles(y,len(y),SR,len(bubbles),np.ascontiguousarray(bubbles,'d'))
 spray=s.jet(r,t,379,2110)+.27*s.jet(r,t,1530,5530)+.42*s.jet(r,t,153,726)
 sheet=spray*envelope*np.clip(.78+.27*s.wander(r,t,51),.06,1.51)
 # A 2–3 cm film makes a weak irregular lateral spill between separate
 # clumps of liquid, not the hollow breaking face of a deep bow wave.
 return a,track(index),s.band(.48*s.unit(sheet)+.35*s.unit(y),241,6570)

@lru_cache(maxsize=1)
def ride():
 table=np.loadtxt(HERE/'inputs/ride.csv',delimiter=',',skiprows=1)
 assert table.shape==(3073,12)
 assert np.allclose(np.diff(table[:,0]),1/192,atol=2e-8)
 return table

@lru_cache(maxsize=1)
def loads():
 """Suspension extension at each corner. Positive bank lifts north side."""
 from scipy.ndimage import gaussian_filter1d
 table=ride()
 t=table[:,0]
 # Vertical position of the sprung body over each wheel. Half-gauge .8 m,
 # wheelbase 1.836 m. Hub Y is already measured relative to center grade.
 body=(table[:,6,None]+np.sin(table[:,7,None])*[.918,.918,-.918,-.918]+
 np.sin(table[:,8,None])*[.8,-.8,.8,-.8])
 extension=body-table[:,1:5]
 # Remove rest offset before differentiating. High frequencies are limited
 # by the 192 Hz solver and the compliance of leather straps and bushings.
 extension-=extension.mean(0)
 strain=gaussian_filter1d(extension,3.,axis=0)
 pace=np.gradient(strain,axis=0)*192
 accel=np.gradient(pace,axis=0)*192
 chassis=np.gradient(np.gradient(table[:,6],axis=0))*192**2
 return t,strain,pace,accel,gaussian_filter1d(chassis,2.)

def bearing_events():
 t,_,_,acc,body=loads()
 for i in range(4):
 intensity=np.abs(acc[:,i])
 # Each reaction is shared between rim and its side of the chassis.
 ix=signal.find_peaks(intensity,distance=47,prominence=5.1,height=6.4)[0]
 for j in ix:
 yield t[j],i,float(intensity[j])

def spring_location(t):
 # Center of the sprung deck in the four-corner wheelbase. Include the
 # 192 Hz heave in the sound-emitting position of the joints.
 body=np.mean([track(i)(t) for i in range(8,12)],axis=0)
 q=ride()
 body[:,1]=13.48+.97+np.interp(t,q[:,0],q[:,6])
 return body

@lru_cache(maxsize=8)
def rolloffs(index):
 """First detectable lift of a supported hoof from the body contact tape."""
 q=ground()[:,index]
 h=q[:,4]
 threshold=.001
 i=np.flatnonzero((h[:-1]<=threshold)&(h[1:]>threshold))
 frac=(threshold-h[i])/(h[i+1]-h[i])
 return q[i,0]+frac/24

@lru_cache(maxsize=1)
def team_loads():
 """Independent estimates of approach speed, impulse and peak reaction."""
 table=np.vstack([np.loadtxt(HERE/'inputs'/('team%d_impacts.csv'%i),delimiter=',',skiprows=1)
 for i in (0,1)])
 known=contacts()
 result={}
 for a,team,leg,leave,speed,x,y,z,impulse,peak in table:
 j=np.argmin(abs(a-known[:,0]))
 if abs(known[j,0]-a)>1e-6 or np.linalg.norm(known[j,1:4]-[x,y,z])>.001:
 raise ValueError('Impact and animation clocks disagree')
 result[round(a*SR)]=(speed,impulse,peak)
 return result

def team_impact(r,time,team,leg):
 """Preserve the force budget as weight moves over one shoe in a stance."""
 idx=4*team+leg
 timeline=ground()[:,idx]
 j=np.clip(round(24*time),3,len(timeline)-1)
 xyz=timeline[j,1:4]
 drop=(timeline[j-2,4]-timeline[j,4])*12.
 speed,impulse,reaction=team_loads().get(round(time*SR),(
 np.clip(drop,.27,.59),197 if leg<2 else 155,2110 if leg<2 else 1750))
 softness=wet(NAMES[idx],time)
 grade=11.4+(-xyz[2]-76)*.065
 crown=np.clip(1+(xyz[1]-grade)*5,.77,1.18)
 contact=s.horse(r,leg,team,speed,impulse,reaction,softness)
 return contact*crown*r.uniform(.74,1.09)

def spring_motion(r):
 """Fretting of the body mounts driven by 192 Hz extension and speed."""
 from scipy.ndimage import gaussian_filter1d
 t,stretch,speed,accel,body=loads()
 u=s.times(t[-1]-t[0]+.44)
 y=np.zeros_like(u)
 # The lower and upper body rings are excited by the same tire work.
 # Only the change in work at the bearing drives the radiating pressure.
 for j in range(4):
 extension=stretch[:,j]
 slip=speed[:,j]
 reaction=12400*extension+687*slip
 power=np.abs(reaction*slip)
 transfer=np.interp(u,t-35,np.sqrt(np.maximum(power,0.)),right=0.)
 # A new asperity can enter when the bearing actually slides.
 distance=np.interp(u,t-35,np.cumsum(abs(slip))/192.)
 knots=np.arange(0,distance[-1]+.000035,.000035)
 path=np.interp(distance,knots,r.normal(size=len(knots)))
 force=path*transfer
 rates=s.band(force,103,2710)
 modes=s.modes(np.gradient(rates),np.array([112,157,238,369,522,835,1383])*r.uniform(.92,1.12,7),
 [.031,.029,.019,.024,.013,.014,.008],[.33,.47,.53,.34,.34,.29,.14])
 # Mechanical work makes heat even when a contact holds. Only
 # moving asperities and brief clearance closures radiate strongly.
 sound=.63*s.radiation(s.unit(modes),.104)+.37*s.radiation(s.unit(rates),.059)
 frac=np.interp(u,t-35,np.clip((abs(slip)-.011)/.124,0.,1.))
 y+=sound*(.042+.17*frac**1.4)
 # Link clearance only closes once for the same chassis event. A load
 # on the opposite corner partly unloads the first rather than doubling it.
 impulsive=np.zeros_like(u)
 for when,index,value in bearing_events():
 k=np.argmin(abs(t-when))
 ratio=abs(speed[k,index])/.16
 share=value/np.sum(abs(accel[k]))
 span=r.uniform(.035,.103)
 p=s.times(span)
 curve=s.ramp(p/.0027)*np.exp(-p/.013)
 contact=s.jet(r,p,158,1160)*curve
 impulse=s.modes(contact,[112,274,487,731,972],
 [.028,.024,.017,.013,.007],[.7,.81,.66,.39,.2])
 amount=np.clip((value/9.)**.68*(.68+ratio*.42)*np.sqrt(share),.12,1.)
 s.add(impulsive,amount*(.49*s.peak(impulse)+.58*s.peak(contact)),when-35)
 y+=.58*s.radiation(s.unit(impulsive),.118)
 y*=s.ramp(u/.34)*s.ramp((u[-1]-u)/.32)
 return s.band(y,85,3250)
