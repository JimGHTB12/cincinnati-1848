"""Close hand and waterline gestures from the animation contact intervals."""
import numpy as np
from scipy.optimize import brentq
from inputs.contacts import positions
from space import SR,HERE,ramp
import json
import sources as s

DRIVE=json.loads((HERE/'inputs/drive.json').read_text())
PINION=np.asarray(DRIVE['centre_m'])
# Corrected #31 trial3b through #28, revision. The 384 Hz
# projection is carried for validation independently of the source clock.
def read_tape(name):
 return np.genfromtxt(HERE/'inputs/turn3b'/(name+'.csv'),delimiter=',',names=True)

PRESSURE,FLANK,CUFF=map(read_tape,('pressure','flank','cuff'))
UP=np.array([.12624169,.98993493,-.06396774])
TANGENT=np.array([-.45199449,0.,-.89202073])
CROWN=PINION+.01919*UP

RACK=json.loads((HERE/'inputs/rack.json').read_text())
assert RACK==DRIVE['gear']
ANGLE=DRIVE['rotation_rad']
RADIUS=RACK['radius_mm']*.001
TRAVEL=RADIUS*ANGLE

def theta(t):
 return ANGLE*ramp((np.atleast_1d(t)-DRIVE['start_s'])/(DRIVE['end_s']-DRIVE['start_s']))

def finger_position(t,thumb=False):
 # gives the wheel spokes in the same world basis as the gear.
 u=np.interp(t,CUFF['time_s'],CUFF['axis_rad'])[:,None]
 return PINION+(.01919*(-1 if thumb else 1))*(np.cos(u)*UP+np.sin(u)*TANGENT)


def contact(thumb=False):
 """Rim contact response at the native 2 ms update.

 The nearest skin material point is followed against the moving brass
 over each interval. Do not differentiate successive nearest vertices.
 Area is a relative pressure integral, not a force in newtons.
 """
 name='thumb' if thumb else 'index'
 t=FLANK['time_s']
 proximity=FLANK[name+'_gap_mm']
 activation=FLANK[name+'_activation']
 area=np.interp(t,PRESSURE['time_s'],PRESSURE[name+'_pressure_area_mm2'])
 accepted=(proximity<=.2)&(activation>0.)&(area>0.)
 area=np.where(accepted,area*activation,0.)
 speed=FLANK[name+'_tangent_mm_s']*.001
 # All material anchors co-rotate during the lock, even though the
 # interval ending at the first locked sample can still report motion.
 locked=np.interp(t,PRESSURE['time_s'],PRESSURE['grip_lock'])>=1.-1.e-9
 return t,area/area.max(),np.where(locked,0.,speed),FLANK['load']


def brush_interval():
 t,area,_,load=contact(True)
 idx=np.flatnonzero((area>0)&(t<1.26)&(load==0.))
 return t[idx[0]],t[idx[-1]]


def finger_intervals(thumb=False):
 """First positive *loaded* contact and last supported skin on the rim."""
 t,area,_,load=contact(thumb)
 return t[np.flatnonzero((area>0)&(load>0))[0]],t[np.flatnonzero(area>0)[-1]]


def micro_slip(r,thumb=False,brush=False):
 """Spatial roughness sampled by the slipping pad.

 Frictional work varies with normal load and relative tangential speed.
 Multiplying the asperities by sqrt(power) silences static support.
 A separate quiet segment carries the grazing thumb before the pinch.
 """
 from scipy.ndimage import gaussian_filter1d
 if brush and not thumb:raise ValueError('No free index brush')
 a,b=brush_interval() if brush else finger_intervals(thumb)
 u=s.times(b-a+.018)
 t,area,speed,load=contact(thumb)
 strength=area*(.10+.90*load)
 keep=t<=b if brush else t>=a
 # Smooth only the contact load. A time blur applied to work itself
 # leaks rubbing into the stationary, fully engaged interval.
 support=gaussian_filter1d(strength,.0039/np.median(np.diff(t)))
 power=np.interp(a+u,t,np.where(keep,support*speed,0.))
 # A random, stationary spatial profile of brass and skin. A coarser
 # component represents ridges, with independent fine surface wear.
 v=np.interp(a+u,t,speed)
 distance=np.cumsum(v)/SR
 profile=np.zeros(len(u))
 for spacing,weight in [(1.9e-5,.82),(6.1e-5,.56),(.00021,.29)]:
 length=4+int(distance[-1]/spacing)
 grain=gaussian_filter1d(r.standard_normal(length),.6)
 profile+=weight*np.interp(distance,np.arange(length)*spacing,grain)
 drive=s.band(profile*np.sqrt(np.maximum(0.,power)),187,6190)
 # The contact itself remains quiet once both skin patches stick.
 return drive


def carriage_position(t):
 return PINION+(RADIUS*theta(t)[:,None])*TANGENT


def pads(r,d,thumb=False,release=False):
 """Dissipative pad response to changing supported area during a pinch."""
 from scipy.ndimage import gaussian_filter1d
 t=s.times(d)
 begin,end=finger_intervals(thumb)
 t0=end-.058 if release else begin
 tick,area,_,load=contact(thumb)
 support=np.interp(t+t0,tick,area*(.12+.88*load))
 loading=np.gradient(gaussian_filter1d(support,SR*.0091))
 load=np.maximum(0.,-loading if release else loading)
 u=np.sqrt(load/max(load.max(),1.e-12))
 surface=(s.jet(r,t,379,1530)+.32*s.jet(r,t,1100,3400))
 pressure=u*surface*(.81+.17*s.wander(r,t,129))
 body=s.modes(pressure,[223,473,818,1324,2163,3110],
 [.008,.009,.006,.004,.004,.003],[.22,.4,.49,.38,.36,.22])
 return .77*s.unit(pressure)+.23*s.unit(body)

def engagement():
 # The measured minimum tooth gap is a proxy for the initial clearance.
 gap=RACK['min_flank_gap_mm']*.001
 dt=DRIVE['end_s']-DRIVE['start_s']
 return DRIVE['start_s']+brentq(lambda a:-TRAVEL*ramp(a/dt)-gap,0.,dt)

def rack(r):
 """A single slow engagement through 0.81 tooth pitch on the lens carrier."""
 from scipy.interpolate import CubicSpline
 t=s.times(.366)
 period=DRIVE["end_s"]-DRIVE["start_s"]
 u=np.clip(t/period,0,1)
 distance=-TRAVEL*ramp(u)
 speed=-TRAVEL*6*u*(1-u)/period
 # Feedback of surface roughness into the normal force. A spatial trace
 # is read at the instantaneous rack speed, including smooth start/stop.
 pitch=.00000089
 x=np.arange(-.00003,-TRAVEL+.00004,pitch)
 track=CubicSpline(x,r.standard_normal(len(x)))
 strain=track(distance)*np.maximum(0.,speed/speed.max())**.67
 drive=.74*strain+.26*s.jet(r,t,702,4680)*np.sqrt(speed/speed.max())
 load=engagement()-DRIVE['start_s']
 # A grazing tooth face drawn under continuous finger pressure excites
 # a distributed contact patch. Even the leading asperities rise gently.
 u=s.times(.068)
 force=s.jet(r,u,258,2671)*np.exp(-u/.012)*ramp(u/.0044)
 s.add(drive,.14*force,load)
 drive*=ramp((t-load+.003)/.015)
 brass=s.modes(drive,[731,1217,1604,2418,3375,5370],
 [.008,.011,.009,.006,.005,.005],[.33,.44,.58,.61,.36,.26])
 foot=s.modes(drive,[157,237,381,681,838,1052],
 [.023,.016,.011,.009,.008,.006],[.56,.69,.37,.64,.26,.21])
 # Weight the rubbing pinion over the wooden stop and gate the
 # drive by measured travel. Modal decay lasts only a few milliseconds.
 # A small metal contact radiates more efficiently as its velocity
 # changes. Its acceleration is distinct from the force in the timber.
 metal=s.band(np.gradient(brass),824.,5380.)
 roll=.285*s.unit(metal)+.036*s.unit(foot)+.679*s.unit(drive)
 return s.band(roll*ramp((period+.011-t)/.023),524,4820)

def sleeve(t):
 """World centroid of linen at the wrist, independent of wheel movement."""
 return np.column_stack([np.interp(t,CUFF['time_s'],CUFF['cuff_'+k+'_m']) for k in 'xyz'])

def cuff(r,d):
 t=s.times(d)
 pressure=s.contour(t,[0,.18,.51,.71,.58,.23,.31,0])*np.clip(1+.19*s.wander(r,t,29),0,1.7)
 weave=s.jet(r,t,420,2430)+.34*s.jet(r,t,1800,7210)
 return weave*pressure*np.clip(1+.42*s.wander(r,t,122),.12,1.65)

def crossings():
 """Two separate zeros of near-side front hoof height in world metres."""
 for a,b in ((54.63,55.15),(55.15,55.67)):
 t=brentq(lambda t:positions(t)[1,1],a,b)
 p=positions(t)[1]
 v=(positions(t+.0005)[1]-positions(t-.0005)[1])*1000.
 p[1]=.047
 yield t,p,v

