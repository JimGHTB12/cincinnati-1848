"""Time varying binaural Green's function for the Cincinnati waterfront."""
import ctypes as ct
import csv,os,hashlib,tempfile,json
from pathlib import Path
import subprocess
import numpy as np
from scipy import fft, signal
from scipy.interpolate import CubicSpline
from screens import Screens, insertion
import ears
import relief
import district
from weather import TEMP, RH, PRESSURE, WIND, C, flight

HERE=Path(__file__).resolve().parent
# Compile the exact native source, including when a zip extraction preserved
# the old timestamps. Atomic replacement permits parallel preview processes.
CACHE=HERE/'.working'
CACHE.mkdir(exist_ok=True)
LIB=CACHE/('wave-'+hashlib.sha256((HERE/'wave.cpp').read_bytes()).hexdigest()[:20]+'.so')
if not LIB.exists():
    with tempfile.TemporaryDirectory(dir=CACHE) as directory:
        path=Path(directory)/'wave.so'
        subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(HERE/'wave.cpp'),'-o',str(path)],check=True)
        os.replace(path,LIB)
lib=ct.CDLL(str(LIB))
F32=np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS')
F64=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.readwave.argtypes=[F32,ct.c_int,F64,ct.c_int,ct.c_int,F32]
lib.bubbles.argtypes=[F32,ct.c_int,ct.c_int,ct.c_int,F64]
lib.readwave.restype=lib.bubbles.restype=None

SR=48000
D=60
N=SR*D
H=SR//48  # Frame and half-frame listener knots, two per exposure.
FREQ=fft.rfftfreq(2*H,1/SR)
WIN=signal.windows.hann(2*H,sym=False).astype('f')

def air(f, temp=TEMP, humidity=RH, pressure=PRESSURE):
    """ISO 9613-1 pure-tone pressure decay in dB/metre. RH in percent."""
    T=temp+273.15
    p=pressure/101.325
    r=T/293.15
    h=humidity*10**(-6.8346*(273.16/T)**1.261+4.6151)/p
    o=p*(24+4.04e4*h*(.02+h)/(.391+h))
    n=p*r**-.5*(9+280*h*np.exp(-4.17*(r**(-1/3)-1)))
    return 8.686*f*f*(1.84e-11*r**.5/p+r**-2.5*(
        .01275*np.exp(-2239.1/T)/(o+f*f/o)+.1068*np.exp(-3352/T)/(n+f*f/n)))

ABSORB=(air(FREQ)*np.log(10)/20).astype('f')
ROUGH=((2*np.pi*FREQ/C)**2).astype('f')
HEAD=ears.sphere(SR,H,C)
PACKET=district.broadside("EMBASSY")

def length(v):
    return np.sqrt((v*v).sum(axis=-1))
def unit(v):
    return v/np.maximum(1e-8,length(v))[:,None]
def ramp(x):
    x=np.clip(x,0,1)
    return x*x*(3-2*x)
def window(x,l,r,w):
    return ramp((x-l+w)/w)*ramp((r+w-x)/w)

class Camera:
    def __init__(self,path,order=None):
        self.shots=[]
        self.screens=district.scene(lib)
        with open(path) as fp: rows=list(csv.reader(fp))[1:]
        if len(rows)!=1440:
            raise ValueError('Camera must be a complete minute at 24 fps')
        data=np.array([row[:11] for row in rows],float)
        if not np.all(np.isfinite(data)) or np.max(abs(data[:,0]-np.arange(1440)/24))>1e-4:
            raise ValueError('Check camera times, number of columns or nonfinite poses')
        shot_ids=np.asarray([float(row[-1]) for row in rows])
        if np.any(shot_ids!=np.rint(shot_ids)):
            raise ValueError('Expected integer take IDs')
        cuts=np.r_[0,1+np.flatnonzero(np.diff(shot_ids)),1440]
        self.ids=shot_ids[cuts[:-1]].astype(int).tolist()
        if len(set(self.ids))!=len(self.ids) or min(np.diff(cuts))<2:
            raise ValueError('Use a different shot ID after every cut')
        for a,b in zip(cuts,cuts[1:]):
            self.shots.append((a/24,b/24,CubicSpline(data[a:b,0],data[a:b,1:])))
        self.takes=dict(zip(self.ids,self.shots))
        # A new camera receives its source order unless its exact digest is
        # named in the director's assembly. Physical IDs need not be sequential.
        self.assembly=None
        digest=hashlib.sha256(Path(path).read_bytes()).hexdigest()
        for candidate in ('assemblyC.json','assemblyB.json'):
            rec=json.loads((HERE/'inputs'/candidate).read_text())
            if digest not in (rec['sha'].get('survey.csv'),rec['sha'][rec['trajectory']]):continue
            if (rec['total_frames'],rec['fps'],rec['sample_rate'],rec['total_samples'])!=(1440,24,SR,N):
                raise ValueError('Timing mismatch in '+candidate)
            self.assembly=candidate
            if order is None:order=[shot['shot'] for shot in rec['shots']]
            if order==[shot['shot'] for shot in rec['shots']]:
                for shot in rec['shots']:
                    a,b,_=self.takes[shot['shot']]
                    if (round(24*a),round(24*b))!=(shot['source_start'],shot['source_stop']):
                        raise ValueError('Incorrect source range in '+candidate)
            break
        self.order=list(self.ids) if order is None or order=='source' else list(order)
        if sorted(self.order)!=sorted(self.ids):
            raise ValueError('Edit must permute the complete, original shot IDs')
        self.shifts={}
        self.frame_map=np.empty((1440,3),dtype=int)
        dst=0
        for index in self.order:
            a,b,_=self.takes[index]
            lo,hi=round(24*a),round(24*b)
            self.shifts[a]=(dst-lo)/24
            out=np.arange(dst,dst+hi-lo)
            self.frame_map[out]=np.column_stack((out,np.arange(lo,hi),np.full(len(out),index)))
            dst+=hi-lo
    def local(self,x):
        """Conform a continuous near-ear wind field without clicks at jumps."""
        if self.order==self.ids:return x
        result=np.empty_like(x)
        for index in self.order:
            a,b,_=self.takes[index]
            start=round((a+self.shifts[a])*SR)
            u,v=round(a*SR),round(b*SR)
            result[start:start+v-u]=x[u:v]
        for i,j in zip(self.order,self.order[1:]):
            a=self.takes[i][1]
            b=self.takes[j][0]
            if a==b:continue
            # The random near-ear field is sampled beyond the end guards
            # by even reflection, never by skipping a picture exposure.
            cut=round((b+self.shifts[b])*SR)
            n=round(.035*SR)
            offsets=np.arange(-n,n)
            def read(start):
                idx=round(start*SR)+offsets
                return x[np.where(idx<0,-idx,np.where(idx>=N,2*N-2-idx,idx))]
            a1=.5*np.pi*ramp((offsets+n)/(2*n))
            result[cut-n:cut+n]=read(a)*np.cos(a1)+read(b)*np.sin(a1)
        return result
    def curve_at(self,t):
        return next(curve for a,b,curve in self.shots if a<=t<b)
    @staticmethod
    def pose(curve,t):
        p=curve(np.clip(t,*curve.x[[0,-1]]))
        f=unit(p[:,3:6]-p[:,:3])
        r=unit(np.cross(f,[0,1,0]))
        u=np.cross(r,f)
        r=r*np.cos(p[:,9:10])+u*np.sin(p[:,9:10])
        return p[:,:3],r,f

def at(x,t):
    return x(t) if callable(x) else np.broadcast_to(x,(len(t),3))

def rays(src,t,eye,mode):
    """Retarded source solve. Finite reflectors use smooth edge visibility."""
    q=t
    for _ in range(3):
        s=at(src,q)
        im=s.copy().astype(float)
        if mode=='water': im[:,1]*=-1
        if mode in ('slate','pavers','apron','deck','terrace'):
            slope,base={'terrace':(.03,11.36),'deck':(0.,7.625),'slate':(0.,18.40),'pavers':(.065,6.46),'apron':(.15,0.)}[mode]
            normal=np.array([0.,1.,slope])/np.hypot(1,slope)
            signed=(s[:,1]+slope*s[:,2]-base)/np.hypot(1,slope)
            im-=2*signed[:,None]*normal
        if mode in ('row','front','hull'):
            z={'row':-76,'front':-135,'hull':PACKET[0]}[mode]
            im[:,2]=2*z-im[:,2]
        if mode.startswith('quay'):
            # Unfold alternating Cassilly masonry and moored upper deckhouse walls.
            degree=int(mode[4:])
            mid,width=-35.,82.
            im[:,2]=mid+degree*width+(-1)**abs(degree)*(s[:,2]-mid)
        if mode.startswith('alley'):
            degree=int(mode[5:])
            im[:,0]=20*degree+(-1)**abs(degree)*im[:,0]
        v=im-eye
        d=length(v)
        ray=unit(v)
        # Wind projection between physical endpoints, not between virtual images.
        specular=None
        if mode=='water':
            u=eye[:,1]/np.maximum(.01,eye[:,1]+s[:,1])
            specular=eye+u[:,None]*v
        q=t-flight(s,eye,d,specular)
        if not callable(src): break
    g=1/np.sqrt(.75**2+d*d)
    blur=np.zeros(len(t))
    if mode=='water':
        hit=specular
        south=432-.233*(hit[:,0]-290)
        g*=.988*window(hit[:,2],0,south,1.5)*(s[:,1]>0)*(eye[:,1]>0)
        blur=2*(.017*ray[:,1])**2
    elif mode in ('slate','pavers','apron','deck','terrace'):
        receiver=(eye[:,1]+slope*eye[:,2]-base)/np.hypot(1,slope)
        u=receiver/np.maximum(.01,receiver+signed)
        hit=eye+u[:,None]*v
        # Rough, silt-filled cobbles scatter high frequencies and absorb at grazing.
        contact=np.abs(ray@normal)
        if mode=='terrace':
            g*=(.17+.33*np.sqrt(contact))*window(hit[:,0],-465,-115,3)*window(hit[:,2],-650,-430,5)
            rough=.022
        elif mode=='deck':
            g*=.58*window(hit[:,0],23.,63.,.66)*window(hit[:,2],6.3,17.6,.66)
            rough=.008
        elif mode=='slate':
            g*=.74*window(hit[:,0],282,298,.55)*window(hit[:,2],503,517,.55)
            rough=.003
        else:
            g*=(.26+.45*np.sqrt(contact))*window(hit[:,0],-340,149,2)
            g*=window(hit[:,2],-140,-76,1) if mode=='pavers' else window(hit[:,2],-76,0,1)
            rough=.018
        g*=ramp(signed/.095)*ramp(receiver/.095)
        blur=2*(rough*contact)**2
    elif mode=='hull':
        # Pressure reflection below the guards. Both endpoints must be on
        # the wet side. Use the actual flat run between shoulder and quarter.
        u=(eye[:,2]-z)/np.maximum(.001,eye[:,2]+s[:,2]-2*z)
        hit=eye+u[:,None]*v
        g*=.68*window(hit[:,0],PACKET[1],PACKET[2],.69)*window(hit[:,1],.0,1.82,.14)
        g*=ramp((s[:,2]-z)/.16)*ramp((eye[:,2]-z)/.16)
        blur=2*(.012*ray[:,2])**2
    elif mode in ('row','front'):
        u=(eye[:,2]-z)/np.maximum(.01,eye[:,2]+s[:,2]-2*z)
        hit=eye+u[:,None]*v
        bounds=(10,149,11.4,28) if mode=='row' else (-340,-10,15,32)
        g*=.73*window(hit[:,0],*bounds[:2],4)*window(hit[:,1],*bounds[2:],2)
        g*=ramp((s[:,2]-z)/2)*ramp((eye[:,2]-z)/2)
        blur=2*(.005*ray[:,2])**2
    elif mode.startswith('quay'):
        g*=window(s[:,2],-76,6,1)*window(eye[:,2],-76,6,1)
        for k in range(abs(degree)):
            plane=mid+np.sign(degree)*width*(k+.5)
            u=(plane-eye[:,2])/np.where(abs(v[:,2])>.001,v[:,2],1)
            hit=eye+u[:,None]*v
            if (degree<0)==(k%2==0):
                g*=.74*window(hit[:,0],10,149,4)*window(hit[:,1],11.4,28,1.5)
            else:
                g*=.49*window(hit[:,0],16,129,2)*window(hit[:,1],2,12,2)
        blur=2*(.006*ray[:,2])**2*abs(degree)
    elif mode.startswith('alley'):
        g*=.67**abs(degree)*window(eye[:,0],-10,10,2)*window(s[:,0],-10,10,2)
        for k in range(abs(degree)):
            wall=np.sign(degree)*(10+20*k)
            u=(wall-eye[:,0])/np.where(abs(v[:,0])>.001,v[:,0],1)
            hit=eye+u[:,None]*v
            # West of Broadway the open landing extends to Front, Z=-135.
            south=-76 if (degree>0)==(k%2==0) else -135
            g*=window(hit[:,2],-300,south,3)*window(hit[:,1],11,29,2)
        blur=2*(.004*ray[:,0])**2*abs(degree)
    return q,ray,d,g,blur

def binaural(x,start,src,camera,modes=('direct','water','row','front'),edit=.135,
             *,only=None,into=None,screen=True):
    out=np.zeros((N,2),'f') if into is None else into
    fade=edit
    for a,b,curve in camera.shots:
        if only is not None and a!=only:continue
        if start>b+fade or start+len(x)/SR+10<a-fade:continue
        # Both takes continue on their original clocks through the overlap.
        # No crossfade samples are time-stretched or drawn from other takes.
        shift=getattr(camera,'shifts',{}).get(a,0.)
        # Moving to the close wheel position advances the direct sound by
        # up to 46 ms. A long overlap there plays each iron strike twice.
        near_cut=1016/24
        left=min(fade,.041) if a==near_cut else fade
        right_fade=min(fade,.041) if b==near_cut else fade
        lo=max(0,round((a+shift-left)*SR))
        lo-=lo%H  # Extra samples carry zero edit weight.
        hi=min(N,round((b+shift+right_fade)*SR))
        t=(lo+np.arange(-H,hi-lo+3*H,H))/SR-shift
        eye,right,forward=camera.pose(curve,t)
        raw=np.zeros(((len(t)-1)*H,2),'f')
        for mode in modes:
            q,ray,d,g,blur=rays(src,t,eye,mode)
            idx=np.where((q>=start-.06)&(q<=start+len(x)/SR+.06)&(g>1e-8))[0]
            if not len(idx): continue
            i=max(0,idx[0]-1)
            j=min(len(t)-1,idx[-1]+1)
            if j-i<2: continue
            side=np.clip((right*ray).sum(axis=1),-1,1)
            front=(ray*forward).sum(axis=1)
            elevation=(ray*np.cross(right,forward)).sum(axis=1)
            outer=ears.pinna(FREQ,elevation[i+1:j],front[i+1:j])
            obstruction=None
            blockers=getattr(camera,'screens',None)
            if screen and blockers is not None and mode in ('direct','water'):
                source=at(src,q[i+1:j])
                receiver=eye[i+1:j]
                if mode=='direct':
                    import freight
                    excess=blockers.detour(source,receiver)
                    excess=np.maximum(excess,freight.additional(source,receiver,t[i+1:j]))
                else:
                    u=receiver[:,1]/np.maximum(.01,receiver[:,1]+source[:,1])
                    hit=receiver+(source-receiver)*u[:,None]
                    hit[:,1]=0.
                    excess=blockers.detour(source,hit)+blockers.detour(hit,receiver)
                if np.any(excess>1e-7):
                    # Smooth the discretized silhouette as the camera passes an edge.
                    excess=np.convolve(np.pad(excess,2,mode='edge'),[.07,.22,.42,.22,.07],'valid')
                    obstruction=insertion(excess,FREQ,C)
            # Woodworth rigid sphere approximation for lateral path difference.
            itd=.0875*(np.arcsin(side)+side)/C
            for ear,sign in enumerate((-1,1)):
                cursor=((q+sign*.5*itd-start)*SR)[i:j+1].copy()
                w=np.empty((j-i)*H,'f')
                lib.readwave(x,len(x),cursor,j-i,H,w)
                frames=np.lib.stride_tricks.sliding_window_view(w,2*H)[::H]
                sl=slice(i+1,j)
                response=ears.interpolate(HEAD,sign*side[sl])
                logmag=d[sl,None].astype('f')*ABSORB+blur[sl,None].astype('f')*ROUGH
                if obstruction is not None:logmag+=obstruction
                mag=np.exp(-logmag,out=logmag)*g[sl,None].astype('f')
                response*=outer
                response*=mag
                y=fft.irfft(fft.rfft(frames*WIN)*response,overwrite_x=True)
                raw[i*H:(j-1)*H,ear]+=y[:,:H].ravel()
                raw[(i+1)*H:j*H,ear]+=y[:,H:].ravel()
        clock=np.arange(lo,hi)/SR-shift
        weight=np.ones(len(clock))
        if a+shift>1e-6: weight*=np.sin(.5*np.pi*ramp((clock-a+left)/(2*left)))
        if b+shift<D-1e-6: weight*=np.cos(.5*np.pi*ramp((clock-b+right_fade)/(2*right_fade)))
        out[lo:hi]+=raw[H:H+hi-lo]*weight[:,None]
    return out

def hill(x,start,src,camera,seed):
    """Terrain energy with exact path times at each shot midpoint."""
    out=np.zeros((N,2),'f')
    emitter=at(src,np.array([start+min(.9,len(x)/SR*.45)]))[0]
    for a,b,curve in camera.shots:
        if start>b+.28 or start+len(x)/SR+22<a-.28:continue
        mid=.5*(a+b)
        eye=curve(mid)[:3]
        for center,delay,ir in relief.clusters(emitter,eye,SR,seed,air):
            second=length(center-eye)/C
            if start+delay+second>b+.56 or start+delay+second+(len(x)+len(ir))/SR<a-.56:
                continue
            tail=signal.oaconvolve(x,ir)
            binaural(tail,start+delay,center,camera,('direct',),edit=.28,
                     only=a,into=out,screen=False)
    return out

def town(x,start,src,camera,seed):
    """Early returns from the registered facade network around the tower."""
    out=np.zeros((N,2),'f')
    for a,b,curve in camera.shots:
        if start>b+.36 or start+len(x)/SR+7<a-.36:continue
        eye=curve(.5*(a+b))[:3]
        rays=district.scatter(src,eye,camera.screens,seed)
        for center,delay,ir in relief.apertures(rays,eye,SR,air,cutoff=5700):
            if start+delay>b+.32:continue
            tail=signal.oaconvolve(x,ir)
            binaural(tail,start+delay,center,camera,('direct',),edit=.28,
                     only=a,into=out,screen=False)
    return out
