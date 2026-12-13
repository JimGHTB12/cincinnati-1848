"""Free-surface contact using the water solver's samples in the yawl frame."""
from functools import lru_cache
import hashlib
import json
import numpy as np
from scipy.signal import find_peaks,lfilter,butter,sosfiltfilt
from space import HERE,SR,lib,ramp
import sources as s

POINTS=np.array([[0,0,0],[1.75,0,0],[-1.75,0,0],[0,.61,0],[0,-.61,0]])
NAMES=('center','bow','stern','port','starboard')

@lru_cache(maxsize=2)
def response(shot):
 inputs=HERE/'inputs'
 meta=json.loads((inputs/'probe_levels.json').read_text())
 for path in ('probe_levels.csv','probes.csv'):
 expected=meta['sha256']['evidence/'+path if path=='probes.csv' else path]
 if hashlib.sha256((inputs/path).read_bytes()).hexdigest()!=expected:
 raise ValueError('Mixed river probe versions')
 h=np.loadtxt(inputs/'hull.csv',delimiter=',',skiprows=1)
 flow=np.loadtxt(inputs/'probe_levels.csv',delimiter=',',skiprows=1)
 pose=h[h[:,0]==shot]
 pressure=flow[flow[:,0]==shot][48:]
 t=pose[:,1]
 assert np.allclose(pressure[:,1],t,rtol=0,atol=1e-6)
 rigid=pose[:,2:14].reshape(-1,4,3)
 y=(np.column_stack([np.ones(5),POINTS])@rigid)[:,:,1]
 displacement=pressure[:,2:]-y
 return t,rigid,displacement,np.gradient(displacement,axis=0)*24

def position(shot,point):
 t,rigid,_,_=response(shot)
 xyz=np.r_[1.,point]@rigid
 def place(u):
 return np.column_stack([np.interp(u,t,col) for col in xyz.T])
 return place

def strikes(shot,index):
 t,rigid,displacement,velocity=response(shot)
 v=velocity[:,index]
 # Contact flux is proportional to wetted area times approach velocity.
 # Break up only at the leading face, preserving the quiet downward return.
 k=find_peaks(v,height=.058,distance=11)[0]
 when=[]
 amplitudes=[]
 # Peak closing speed can precede contact. At sub-frame resolution
 # locate the zero of relative immersion and discard crests that miss.
 height=displacement[:,index]
 for i in k:
 j=i
 while j<len(t)-1 and height[j]<0 and v[j]>0 and t[j]-t[i]<.24:
 j+=1
 if height[j]<0:continue
 a=t[i]
 if j>i:
 q=-height[j-1]/(height[j]-height[j-1])
 a=t[j-1]+q*(t[j]-t[j-1])
 wetted=max(0.,height[j:min(j+5,len(t))].max())
 flux=np.interp(a,t,v)*np.sqrt(max(.001,wetted)/.01)
 when.append(a)
 amplitudes.append(max(.08,flux/.105)**.81)
 return np.asarray(when),np.asarray(amplitudes)

def wake(r,shot,index):
 """Short broadband surface motion with a delayed cluster of free bubbles."""
 time,rigid,disp,vel=response(shot)
 t=s.times(time[-1]-time[0]+.39)
 y=np.zeros(len(t),'f')
 v=np.maximum(vel[:,index],0.)
 vrel=np.interp(t,time-time[0],v,right=0.)/.12
 wet=ramp(np.interp(t,time-time[0],disp[:,index])/.006)
 rub=s.hydraulic(r,t,391.,2431.,.48,.55)+.45*s.hydraulic(r,t,1360.,2530.,.48,.44)
 # A small portion of the bottom is always in the water. Pressure
 # transfer up the strake strengthens only as the local crest arrives.
 y+=.0079*(.19+.44*wet+np.sqrt(vrel))*rub*(.83+.16*s.wander(r,t,19))
 # Groups of droplets trail the bow as the surface runs aft. The
 # sweep is continuous for the faster approach and quiet under lee.
 run=s.hydraulic(r,t,879.,3628.,.57,.52)+.28*s.hydraulic(r,t,3014.,4960.,.44,.61)
 mod=np.clip(.66+.17*s.wander(r,t,4.8)+.15*s.wander(r,t,62),.07,1.17)
 y+=.0087*run*mod*(.23+.41*wet+np.sqrt(vrel))
 bubbles=[]
 arrivals,levels=strikes(shot,index)
 for when,w in zip(arrivals,levels):
 q=when-time[0]
 # A crest rolls along several strakes before the whole patch
 # radiates. The hull is slower at the start of shot four.
 w=w**.68
 if shot==4 and index==1:
 w*=.59+.41*ramp(q/.49)
 d=r.uniform(.12,.26)
 a=s.times(d*3.7)
 u=a/d
 envelope=ramp(u/.56)*np.exp(-u*1.2)
 slap=.047*s.hydraulic(r,a,338.,2294.)+.056*s.hydraulic(r,a,925.,3350.)+.026*s.hydraulic(r,a,2475.,3813.)
 s.add(y,w*.48*envelope*slap*np.clip(.77+.24*s.wander(r,a,52),.1,1.5),q)
 for j in range(r.poisson(54*w)):
 rad=np.clip(r.lognormal(-6.49,.635),.00023,.0083)
 bubbles.append((q+r.gamma(1.63,d*.697),rad,
 w*r.uniform(.012,.049),r.uniform(1.37,3.33)))
 if w>.8:
 # Water runs down a lapstrake edge after the crest goes past.
 for j in range(r.integers(2,11)):
 bubbles.append((q+d*1.7+r.exponential(.077),r.uniform(.00038,.0025),
 w*r.uniform(.016,.057),r.uniform(.87,1.72)))
 # Only air pockets actually entrained while wet are excited. Already
 # formed bubbles can keep ringing after the crest recedes.
 if bubbles:
 foamy=np.zeros_like(y)
 lib.bubbles(foamy,len(y),SR,len(bubbles),np.ascontiguousarray(bubbles,'d'))
 persistence=lfilter([.00024],[1.,-.99976],wet)
 y+=.76*foamy*np.minimum(1.,wet+.78*persistence)
 return s.band(y,131,10800)*ramp(t/(.29 if shot==4 else .14))*ramp((t[-1]-t)/.56)

def cues():
 for shot in (3,4):
 for index in (1,2,3,4):
 t,amplitude=strikes(shot,index)
 point=POINTS[index]+[0,0,.066]
 for a,p in zip(t,position(shot,point)(t)):
 yield a,p,'yawl water contact '+NAMES[index]


# Adapted from the four-station wet-plank calculation.
def fraction(shot, index, start, samples):
 """Pressure scale from the positive hydrostatic work per unit surface area."""
 if not index:
 return np.ones(samples)
 t,_,displacement,velocity=response(shot)
 h=np.maximum(displacement[:,index],0.)
 v=velocity[:,index]
 # Rising water loads a strake directly. Film runoff couples less
 # effectively. The partial submergence floor and 2.3 W/m² knee are
 # design assumptions. An amplitude fraction is the square root of power.
 work=998.*9.80665*h*(np.maximum(v,0.)+.13*np.maximum(-v,0.))
 drive=work/(work+2.3)
 # The finite wet patch sheds over 63 ms. Only the load envelope relaxes.
 pole=np.exp(-1/(24*.063))
 smooth=lfilter([1.-pole],[1.,-pole],np.r_[drive,np.zeros(12)])
 nodes=t[0]+np.arange(len(smooth))/24.
 phase=np.interp(start+np.arange(samples)/SR,nodes,smooth,left=0.,right=0.)
 return np.sqrt(.15**2+(1.-.15**2)*phase)


def couple(pressure,shot,index,start,top=365.):
 """Reduce only the continuous low component already reaching the air.

 Shape normalized 1 m pressure before direct and water
 radiation. Do not normalize a second time. Preserve the original crest
 strength for the structural solver by using its unmodified input RMS.
 """
 if not index:return pressure
 env=fraction(shot,index,start,len(pressure))
 low=sosfiltfilt(butter(3,top,fs=SR,output='sos'),pressure)
 return np.ascontiguousarray(pressure-(1.-env)*low,'f')
