"""Canonical placement and round-fibre ABI v1. All dimensions are world metres."""
import ctypes as ct
import numpy as np

def configure(lib):
    p,i=ct.c_void_p,ct.c_int
    for function,types in ((lib.curveLayer23,[i,i,i,i,p,p,p,p]),
                           (lib.movingCurve23,[i,i,i,p,p,p,p]),
                           (lib.geometryCounts23,[p]),(lib.performance23,[p,p])):
        function.argtypes=types
        function.restype=None

def pack(data):
    basis=np.asarray(data['basis'])
    if basis.ndim or basis.dtype.kind!='U' or basis.item() not in ('linear','cubic'):
        raise ValueError('basis must be a scalar Unicode linear or cubic')
    degree=1 if basis.item()=='linear' else 3
    def field(name,kind,shape):
        value=np.asarray(data[name])
        if (value.dtype!=np.dtype(kind) or value.ndim!=len(shape) or
                any(want!=-1 and actual!=want for actual,want in zip(value.shape,shape))):
            raise ValueError((name,value.shape,value.dtype,shape,kind))
        if value.dtype.kind=='f' and not np.isfinite(value).all():
            raise ValueError((name,'nonfinite'))
        return np.ascontiguousarray(value)
    p=field('points','f4',(-1,3))
    i=field('starts','i4',(-1,))
    nv,ns=len(p),len(i)
    if not degree<nv<=2147483647 or not 0<ns<=2147483647 or i.min()<0 or int(i.max())+degree>=nv:
        raise ValueError(('invalid curve extent',degree,nv,ns))
    r=field('radii','f4',(nv,))
    if r.min()<=0:raise ValueError('curve radii must be positive metres')
    colors=field('colors','u1',(ns,3))
    kinds=field('kinds','u1',(ns,))
    if kinds.max()>=128 or np.any(kinds==11):raise ValueError('reserved curve kind')
    controls=np.empty((nv,4),'f4')
    controls[:,:3]=p;controls[:,3]=r
    pigment=np.empty((ns,4),'u1')
    pigment[:,:3]=colors;pigment[:,3]=kinds
    if 'axial' in data:
        arc=field('axial','f4',(nv,))
    else:
        # If disconnected runs share a vertex buffer, never include a chord
        # from the end of one strand to the start of the next in arclength.
        connected=np.zeros(nv,dtype=bool)
        for offset in range(1,degree+1):connected[i+offset]=True
        d=np.empty(nv,'f8');d[0]=0
        d[1:]=np.linalg.norm(np.diff(p,axis=0),axis=1)
        d[~connected]=0
        np.cumsum(d,out=d)
        arc=(d-np.maximum.accumulate(np.where(connected,0.,d))).astype('f4')
        if not np.isfinite(arc).all():raise ValueError('non-finite curve distance')
    return degree,controls,arc,i,pigment

def upload(lib,key,data):
    if data is None:
        lib.curveLayer23(key,0,0,0,None,None,None,None)
        return dict(key=key,segments=0)
    degree,v,arc,i,pigment=pack(data)
    lib.curveLayer23(key,degree,len(v),len(i),v.ctypes.data,arc.ctypes.data,i.ctypes.data,pigment.ctypes.data)
    return dict(key=key,basis='linear' if degree==1 else 'cubic',points=len(v),segments=len(i),
                axial='authored' if 'axial' in data else 'chord',radius_min_m=float(v[:,3].min()),radius_max_m=float(v[:,3].max()))


def moving_cubics(lib,key,mod,k,hz):
    """Three uniformly spaced absolute seconds over one whole exposure.
    Evaluate callbacks and make private copies immediately. Some actors reuse
    scratch buffers across calls. All strata consume this same GAS.
    """
    from hashlib import sha256
    times=[max(0.,k/24+s/hz) for s in (-.5,0.,.5)]
    samples=[];authored=[]
    for t in times:
        data=mod.curves(t)
        if data is None:
            samples.append(None)
            continue
        degree,v,arc,i,p=pack(data)
        if degree!=3 or not np.all((p[:,3]>=42)&(p[:,3]<=45)):
            raise ValueError(('moving cubic requires hair kinds 42..45',key,k))
        authored.append('axial' in data)
        samples.append((v,arc.copy(),i.copy(),p))
    if all(a is None for a in samples):
        return dict(upload(lib,key,None),motion_keys=0,knot_times=times)
    if any(a is None for a in samples):
        raise ValueError(('partial shutter visibility',key,k))
    v,arc,i,p=samples[1]
    for points,axis,ix,material in samples:
        if (points.shape!=v.shape or not np.array_equal(i,ix) or
                not np.array_equal(material,p) or not np.array_equal(points[:,3],v[:,3])):
            raise ValueError(('changing hair topology, pigment or radius',key,k))
    if len(set(authored))!=1:raise ValueError(('mixed rest coordinates',key,k))
    # Keep one axial parameterization even when a strand flexes. Never
    # reparameterize between time strata or multiply its physical radius.
    controls=np.stack([row[0] for row in samples])
    lib.movingCurve23(key,len(v),len(i),controls.ctypes.data,arc.ctypes.data,i.ctypes.data,p.ctypes.data)
    return dict(key=key,basis='cubic',motion_keys=3,knot_times=times,points=len(v),segments=len(i),
                axial='authored' if authored[1] else 'midpoint_chord',radius_min_m=float(v[:,3].min()),
                radius_max_m=float(v[:,3].max()),starts_sha256=sha256(i).hexdigest(),
                pigment_sha256=sha256(p).hexdigest(),axis_sha256=sha256(arc).hexdigest(),
                key_sha256=[sha256(a).hexdigest() for a in controls],
                kinds={int(j):int(n) for j,n in enumerate(np.bincount(p[:,3])) if n})

def readings(lib):
    sizes=np.empty(18,'u8');timings=np.empty((5,3),'f8');counts=np.empty(9,'u8')
    lib.performance23(sizes.ctypes.data,timings.ctypes.data)
    lib.geometryCounts23(counts.ctypes.data)
    labels=('builtin_static_triangles','external_unique_static_triangles','unique_static_triangles',
            'effective_static_triangles','active_dynamic_triangles','active_effective_triangles',
            'placements','templates','active_curve_segments')
    out=dict(zip(labels,map(int,counts)))
    memory=dict(zip(('tracked_live_B','tracked_peak_B','device_used_peak_B','device_total_B',
                     'device_samples','resident_placements','max_child_ias_B'),map(int,sizes)))
    memory.update(ceiling_B=55000000000,sampled_device_within_limit=bool(sizes[2]<=55000000000),
                  strict=bool(sizes[8]),scope='cudaMemGetInfo after Buffer growth and at shutter checkpoints, includes other GPU processes')
    out.update(abi=1,static_billion_met=out['effective_static_triangles']>=1000000000,
               topology='single_level' if sizes[7] else 'resident_child',memory=memory,
               limits=dict(zip(('max_primitives_per_gas','max_instances_per_ias','max_instance_id','max_graph_depth'),map(int,sizes[9:13]))))
    out['builds']={name:dict(count=int(sizes[13+j]),last_ms=float(row[0]),sum_ms=float(row[1]),max_ms=float(row[2]))
                   for j,(name,row) in enumerate(zip(('static_gas','moving_gas','curve_gas','child_ias','root_ias'),timings))}
    out['root_under_10ms']=bool(timings[4,2]<10) if sizes[17] else None
    if sizes[17] and out['placements']!=memory['resident_placements']:
        raise RuntimeError('inconsistent placement upload')
    if memory['strict'] and not memory['sampled_device_within_limit']:
        raise MemoryError('device usage exceeded 55 GB during strict rendering')
    return out

def checkpoint(film):
    result=readings(film.lib)
    film.receipt['performance']=result
    return dict(ias_ms=result['builds']['root_ias']['last_ms'],active_triangles=result['active_effective_triangles'],
                active_curve_segments=result['active_curve_segments'],peak_device_B=result['memory']['device_used_peak_B'])
