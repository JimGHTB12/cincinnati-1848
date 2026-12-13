"""Tender, coal flat and freight wharfboat scantlings in their own mould frames."""
from cargo import *
from rowboat import rowing
from paint import paint
from shipyard import deck

def anchor(b):
    from berths import boats
    candidates=[]
    for hull in boats()[:17]:
        for u in (-23.,-20.9,-18.5,18.4,20.27,22.,23.95):
            for s in [-1,1]:
                q=hull.world([u,1.89+sheer(u),s*(guard(u)-.095)])
                for end in [-1,1]:
                    p=b.world([24.94*end,1.728,0])
                    candidates.append((np.linalg.norm(p-q),end,p,q))
    _,end,p,q=min(candidates,key=lambda v:v[0])
    return end,p,q

def anchor_rings(boats):
    # Identity boat maps these socket plates directly into world space.
    from berths import Boat
    g=Mesh(Boat('PAINTER RINGS',0.,0.,54.,14.7,20.05,0),1)
    for b in boats:
        _,p,q=anchor(b)
        normal=norm(np.cross(p-q,Y))
        g.rod(q-.179*Y,q-.048*Y,.023,iron,13)
        g.ring(q,normal,.064,.012,iron,25,7)
        g.box(q-.069*Y,(.146,.022,.133),iron)
        for sign in [-1,1]:g.rod(q-.07*Y+X*.054*sign,q-.048*Y+X*.054*sign,.011,rust,7)
    return g.arrays()

def make_skiffs(boats,merge,output):
    # Copy only position tracks and geometry. No calls to another team's
    # simulation at render time, and no stale process-global time state.
    moving=[tender(b) for b in boats]
    off=np.cumsum([0]+[len(d['vertices']) for d in moving])
    anchors=np.array([anchor(b)[1:] for b in boats])
    dat=ROOT.parent/'river_sim'/'tenders.npz'
    if not dat.exists():dat=ROOT/'skiffs.npz'
    with np.load(dat,allow_pickle=False) as m:
        names=m['ids'].tolist()
        ids=[b.id for b in boats]
        order=[names.index(i) for i in ids]
        t=m['t']; pose=m['pose'][:,order,:]; centre=m['centre'][order,:]
        assert pose.shape==(3601,5,6) and np.allclose(t,np.arange(len(pose))/60)
        assert np.allclose(centre[:,[0,2]],[[b.x,b.z] for b in boats])
    # Preserve the actual six-component solver state to avoid metre-space
    # cancellation over the western berths when interpolating at shutter times.
    out=merge(moving)
    np.savez(ROOT/'tmp'/'moving.npz',**out,ids=ids,offsets=off,anchors=anchors,t=t,pose=pose,centre=centre)
    (ROOT/'tmp'/'moving.npz').replace(output/'skiffs.npz')
    print('skiffs.npz',len(out['faces']),'moving triangles plus painters',flush=True)
    return anchor_rings(boats)

def barge(g):
    b=g.b
    x=np.linspace(-27,27,109)
    w=b.half(x)
    sides=[]
    for s in [-1,1]:
        a=np.array([np.stack([x,x*0+y,s*w*f],1) for y,f in [(-1.38,.88),(-.77,.953),(0.,1.),(.41,1.),(.83,1.),(1.22,1.),(1.66,1.)]])
        sides.append(a)
        for j in range(len(a)-1):
            g.surface(a[j:j+2],tint(oak,g.r(.63,.96)),s<0)
            g.pipe(a[j],.035,tar,5,Y)
        g.pipe(a[-1],.174,tar,8,Y)
        for u in np.arange(-26.2,27,2.9):
            g.box((u,.83,s*b.half(u)),(.291,1.69,.174),iron)
    g.surface([sides[0][0],sides[1][0]],tar)
    for k in (0,-1):g.surface([sides[0][:,k],sides[1][:,k]],oak,k==0)
    if b.kind=='wharf':
        deck(g,x,w,1.48,.186,planks,tar)
        for z in np.arange(-7,7,.57):
            g.box((0,1.67,z),(53,.006,.031),tar)
        g.box((0,3.695,0),(48.62,4.05,11.63),g.w)
        g.box((0,5.83,0),(50,.318,13.24),tar)
        for s in [-1,1]:
            for j in [-1,0,1]:
                g.box((21*j,3.38,5.84*s),(3.91,3.42,.14),tint(tar,.75))
                for k in [-1,1]:
                    g.box((21*j+2*k,3.36,5.96*s),(.17,3.52,.19),oak)
            for j in [-1,1]:
                paint(g,"DAILY LINE",j*10.61,4.46,5.86*s,14.84,.92)
                for x0 in np.linspace(4.23,17.6,14):
                    g.box((x0*j,2.68,5.83*s),(.025,1.87,.09),tint(g.w,.75))
    else:
        deck(g,x,w,.446,.15,oak,tar)
        # Irregular loose coal. A continuous mound under the faceted pieces prevents holes.
        rng=np.random.default_rng(533+b.style)
        x,z=np.meshgrid(np.linspace(-26,26,100),np.linspace(-7.1,7.1,44))
        height=lambda u,v:1.33+1.89*(1-(u/27)**8)*(1-(v/7.1)**2)*(.84+.19*np.sin(.415*u))
        y=height(x,z)+rng.uniform(-.116,.136,x.shape)
        g.surface(np.stack([x,y,z],2),coal,True)
        p=rng.uniform([-25.6,-6.86],[25.6,6.86],(4228,2))
        v=np.stack([p[:,0],height(*p.T),p[:,1]],1)
        raw=np.array([[1,0,0],[0,0,1],[-1,0,0],[0,0,-1],[0,1,0],[0,-1,0]])
        pieces=v[:,None,:]+(raw+rng.normal(0,.27,(len(p),6,3)))*rng.uniform(.093,.43,(len(p),1,1))
        g.repeat(pieces,[[4,(i+1)%4,i] for i in range(4)]+[[5,i,(i+1)%4] for i in range(4)],[tint(coal,g.r(.68,1.54)) for _ in v])
    for s in [-1,1]:
        p=np.array([25.3*s,1.97,-6.48]);q=np.array([25.87*s,1.05,-(b.z+2.74)/b.scale[2]])
        g.rod(p-.72*Y,p+.41*Y,.23,tar)
        g.line(p,q,.083,cord,.26)
        g.ring(q,Y,.31,.067,iron)
        g.rod(q-.66*Y,q,.11,iron)
def tender(b):
    if b.kind=='skiff':return rowing(b,anchor)
    g=Mesh(b,1)
    barge(g)
    return g.arrays()
