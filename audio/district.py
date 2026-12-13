"""Early outdoor reflections and screening from the scene's survey in metres.

Each facade and deckhouse occupies a finite area. The first-order water
reflection and the idealized facing brick streets are handled by space.rays.
Here the irregular street network provides a later diffuse field and shadows.
"""
import json
from functools import lru_cache
from pathlib import Path
import numpy as np
from weather import flight
from screens import Screens

DATA=Path(__file__).resolve().parent/'inputs'
WEST_HEIGHT={-287.49:7.27,-277.:3.13,-265.85:10.05,-252.19:11.01,
             -219.70:11.30,-181.08:16.75}
RINGS=json.loads((DATA/'bell_locations.json').read_text())
CLOCK=np.array(RINGS['second_presbyterian_louvres_m'])
XAVIER=np.array(RINGS['xavier_belfry_m'])

@lru_cache(maxsize=8)
def geometry(name):
    return json.loads((DATA/(name+'.json')).read_text())

def extrusion(record):
    """Extrude registered bounds. Except where known, infer eaves from floors."""
    x,z,u,w=record['bounds']
    a=record['y_m']
    h=record.get('floors',3)*3.39+.28
    px,_,pz=record['front_xyz']
    if 'ridge_m' in record: h=max(2.8,record['ridge_m']-a-1.2)
    name=record['name']
    if name.startswith("Cassilly's"): h=14.65
    if name.startswith('York Street'): h=18.4-a
    if 'Church' in name or 'Xavier' in name: h=15.5
    if name.startswith('Open riverside loading shed'): h=3.56
    if 'hull on stocks' in name: h=3.1
    if -560<pz<-549: h=WEST_HEIGHT.get(round(px,2),h)
    return [x,a-.25,z,u,a+h,w]

@lru_cache(maxsize=1)
def buildings():
    return np.asarray([extrusion(s) for s in geometry('footprints')])

def hulls():
    """Prismatic pieces following the actual waterline of each boat."""
    ports={s['id']:s for s in geometry('berths')}
    for plan in geometry('waterlines'):
        boat=ports[plan['id']]
        p=np.asarray(plan['xz'])
        # Slice along the principal axis. These local boxes better respect
        # rounded bow and stern than a single box covering the whole keel.
        center=np.array([boat['x'],boat['z']])
        axis=np.linalg.eigh(np.cov(p.T))[1][:,-1]
        proj=(p-center)@axis
        kind=plan['kind']
        top={'skiff':.43,'flat':.95,'wharf':1.37,'raft':.24,'keel':1.05,'ways':2.6}.get(kind,1.82)
        edges=np.linspace(proj.min(),proj.max(),10)
        for a,b in zip(edges,edges[1:]):
            sel=(proj>=a-.25)&(proj<=b+.25)
            if not sel.any():continue
            lo=p[sel].min(0)-.035
            hi=p[sel].max(0)+.035
            yield [lo[0],-1.05,lo[1],hi[0],top,hi[1]]
        if kind not in ('packet','wharf','mill','roadstead'):continue
        # The full beam includes guards and paddle boxes. Only the narrower
        # central cabins obstruct paths above deck, with open space above.
        n=np.array([-axis[1],axis[0]])
        for z0,z1,width,length in [(top,4.91,.53,.69),(4.91,7.625,.47,.62)]:
            if kind=='wharf' and z0>2:continue
            for u in [-.25,0,.25]:
                c=center+u*boat['L']*length*axis
                ext=.5*(abs(axis)*boat['L']*length*.51+abs(n)*boat['B']*width)
                yield [c[0]-ext[0],z0,c[1]-ext[1],c[0]+ext[0],z1,c[1]+ext[1]]

def stacks():
    for fname in ('packet_emitters','house_emitters','household_flues'):
        for stack in geometry(fname):
            x,y,z=stack['xyz']
            r=stack['radius_m']
            height=2.5 if fname=='household_flues' else 12.6
            if r>0:yield [x-r,y-height,z-r,x+r,y,z+r]

@lru_cache(maxsize=1)
def obstacles():
    base=np.loadtxt(DATA/'screens.csv',delimiter=',',skiprows=1)
    # Preserve detailed pilothouse geometry and the modeled Cassilly ridge.
    special=base[[1,4,9,10]]
    return np.vstack([buildings(),list(hulls()),list(stacks()),special])

def scene(lib):
    return Screens(obstacles(),lib)

@lru_cache(maxsize=1)
def facades():
    """Four stratified pressure elements on each of four walls per building."""
    rng=np.random.default_rng(1848092402)
    boxes=buildings()
    p=[]
    for axis in (0,2):
        cross=2-axis
        for sign in (1,-1):
            low,high=boxes[:,:3],boxes[:,3:]
            normal=np.zeros(3)
            normal[axis]=sign
            area=(high[:,cross]-low[:,cross])*(high[:,1]-low[:,1])
            for slot in range(4):
                r=rng.uniform(0.,1.,low.shape)
                r[:,cross]=(slot%2+r[:,cross])*.5
                r[:,1]=(slot//2+r[:,1])*.5
                point=low+(high-low)*r
                point[:,axis]=boxes[:,axis+3*(sign>0)]+sign*.023
                p.append(np.column_stack([point,np.broadcast_to(normal,low.shape),area*.25]))
    return np.vstack(p)

def scatter(src,eye,walls,seed):
    """Sample diffuse returns visible to both endpoints, bounded by path length."""
    src,eye=np.asarray(src),np.asarray(eye)
    q=facades()
    pa=src-q[:,:3]
    pb=eye-q[:,:3]
    a=np.linalg.norm(pa,axis=1)
    b=np.linalg.norm(pb,axis=1)
    na=(pa*q[:,3:6]).sum(1)/np.maximum(a,.001)
    nb=(pb*q[:,3:6]).sum(1)/np.maximum(b,.001)
    d=np.linalg.norm(src-eye)
    valid=(na>0)&(nb>0)&(a>2)&(b>2)&(a+b<d+337)
    point=q[valid,:3]
    if len(point)==0:return point,np.array([]),np.array([]),np.array([])
    shadow=walls.detour(point,np.broadcast_to(src,point.shape))
    shadow+=walls.detour(point,np.broadcast_to(eye,point.shape))
    view=shadow<.023
    # Uniform quadrature form factor. Clamp near-field solid angle so no
    # single element can intercept more than its incident hemisphere.
    area=q[valid,6]
    a,b=a[valid],b[valid]
    spread=np.sqrt(.29*np.minimum(area*na[valid]/(np.pi*a**2),.26)*nb[valid])/b
    spread*=np.random.default_rng(seed).choice([-1.,1.],len(q))[valid]
    delay=flight(src,point,a)+flight(point,eye,b)
    return point[view],delay[view],spread[view],(a+b)[view]

@lru_cache(maxsize=8)
def water_edge(name):
    """Riverward side of an east-west moored packet from its flotation polygon."""
    plan=next(v for v in geometry('waterlines') if v['id']==name)
    p=np.asarray(plan['xz'])
    u=np.unique(p[:,0])
    return u,np.asarray([p[p[:,0]==x,1].max() for x in u])

def riverward(name,x):
    u,z=water_edge(name)
    if not u[0]<=x<=u[-1]:
        raise ValueError(f'{x} is outside {name}')
    return float(np.interp(x,u,z))

def broadside(name):
    """Maximal flat section. The curved ends do not produce a planar image."""
    x,z=water_edge(name)
    front=z.max()
    middle=x[z>=front-1.e-4]
    return float(front),float(middle.min()),float(middle.max())
