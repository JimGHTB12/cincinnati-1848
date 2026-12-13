"""Integrated CUDA film pipeline. Invoke directly through gpu_slot.sh."""
import argparse,os,sys,ctypes as ct,importlib.util,time,subprocess,json
from pathlib import Path
import numpy as np,cupy as cp,cv2
from vision import render_table
from scipy.stats import qmc
import receipt, deformation, placement, contacts40, pane_audit
from daylight import output as daylight, visible, adapt, luminous_y
here=Path(__file__).resolve().parent
os.chdir(here)
root=here.parents[1]
modules=root/'modules'
sys.dont_write_bytecode=True
def load(folder,name):
    loc=modules/folder/(name+'.py')
    key=folder+'_'+name
    sys.path.insert(0,str(loc.parent))
    spec=importlib.util.spec_from_file_location(key,loc)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[key]=mod
    spec.loader.exec_module(mod)
    sys.path.pop(0)
    return mod
vp=ct.c_void_p
ci=ct.c_int
def ptr(a):
    if a is None:return None
    return vp(a.data.ptr if isinstance(a,cp.ndarray) else a.ctypes.data)
class Film:
    def __init__(self,args):
        self.args=args; self.id=0
        self.lib=ct.CDLL(str(here/'renderer.so'),mode=ct.RTLD_LOCAL)
        self.lib.layer.argtypes=[ci,ci,ci,vp,vp,vp,vp,vp,ci]
        self.lib.matrix.argtypes=[ci,vp]
        self.lib.staticPlacements.argtypes=[ci,ci,vp]
        self.lib.staticPlacements.restype=ci
        self.lib.movingLayer.argtypes=[ci,ci,ci,ci,vp,vp,vp,vp,vp]
        self.lib.shoot.argtypes=[ci,ci,ci,ci,ci,vp,vp,vp,ct.c_float,ci]
        placement.configure(self.lib)
        self.lib.init(args.base,args.quality)
        self.lib.materialModes.argtypes=[ci,ci]
        self.lib.materialModes(args.scatter,int(not args.no_glass_guide))
        self.lib.waterVariance.argtypes=[ci]
        self.lib.waterVariance.restype=None
        self.lib.waterVariance(args.wave_variance)
        self.lib.opticalMode.argtypes=[ci,ct.c_float]
        self.lib.sprayStats.argtypes=[vp]
        self.lib.sprayStats.restype=ci
        self.spray_kinds=np.zeros(3,np.int32)
        self.lib.adaptive.argtypes=[ct.c_float,ci]
        self.lib.adaptive(args.adaptive,args.floor)
        self.lib.sampleMean.restype=ct.c_float
        self.lib.radiometry.argtypes=[vp]
        self.radiometry=np.zeros((3,),np.float32)
        self.net=cp.asarray((qmc.Sobol(d=20,bits=32,scramble=False).random_base2(13)*2**32).astype('u4'))
        self.ocular=cp.zeros((128,4),cp.float32)
        self.lib.capture.argtypes=[ct.c_float]*3+[vp,vp,ct.c_uint]
        self.lib.capture(*(args.pano or [0,0,0]),ptr(self.net),ptr(self.ocular),args.seed)
        self.lib.trimYawl.argtypes=[ci,ci,vp,vp,vp]
        if not args.track:args.track="camera.csv"
        self.receipt=receipt.audit(root,here,args)
        import buildstamp
        self.receipt['build']=buildstamp.verify()
        stale=[name for build in self.receipt['build'].values() for name in build['stale']]
        if stale and os.getenv('CINE_VERIFY_BUILD')=='1':raise RuntimeError(('invalidated build',stale))
        if stale: print('Live source newer than compiled version, using signatures in build',stale,flush=True)
        self.receipt['geometry']=[]
        self.rooms=False
        self.receipt['street_sheets']={'camera_and_shadow':False}
        if 'architecture' in args.scene and (modules/'architecture/street.json').is_file():
            evidence=pane_audit.verify_loaded(modules/'architecture',self.receipt['files'])
            self.receipt['street_sheets']=evidence
            self.rooms=evidence['camera_and_shadow']
            if not self.rooms:raise RuntimeError("Sash survey does not match this geometry")
        hull=self.receipt['files'].get('modules/steamboats/scene_embassy.npz',{}).get('sha256','')
        planned=hull.startswith(('c5386703bb4a','ca4909706984','af69ba4e96e3','4a01653c5c52','fce7e5a0000e',))
        self.receipt['packet_sheets']={'camera_and_shadow':bool(hull),'engine_room':planned,'geometry':hull}
        self.room_mask=int(self.rooms)+2*int(bool(hull))+4*int(planned)
        self.lib.opticalMode(self.room_mask,1./args.integration_hz)
        if args.base&4:
            extra=modules/'macro_clutter'/'yawl.npz'
            if extra.is_file():
                with np.load(extra) as add:
                    self.upload(0,add,str(extra.relative_to(root)))
        if args.track:
            table=np.ascontiguousarray(np.loadtxt(root/"director"/args.track,skiprows=1,delimiter=","),np.float32)
            assert table.shape==(1440,12)
            table[:,9]=np.where(table[:,9]<=.00170,table[:,9],.00129)
            self.track=table
            self.lib.cameraTable(ptr(table))
        self.dynamic=[];self.motions=[]
        self.dynamic_curves=[]
        self.receipt['curves']={}
        self.receipt['environment'].update({k:os.getenv(k) for k in ('CINE_SINGLE_LEVEL','CINE_VRAM_STRICT','CINE_ASYNC_GATHER')})
        with np.load(modules/'terrain_levee/data/rut_response.npz') as water:
            self.pool_face_count=len(water['faces'])
        self.receipt['liquids']=dict(cast_layer=-26,flight=[39,40,41],pool=32,continuous_triangles=self.pool_face_count,road_drops=37,hoof_drops=38)
        self.events40=contacts40.schedule(modules/'splash_caustics'/'events.inl')
        self.receipt['liquids'].update(continuous_contacts=True,hoof_sheet_frames=[1327,1334],road_sheet_events=len(self.events40))
        self.fluids=[load(name,'fields') if name in args.fields else None for name in ['river_sim','atmosphere_sim']]
        breeze=load('breeze46','dynamic') if 'breeze46' in args.scene else None
        if breeze and not {'steamboats','architecture'}<=set(args.scene):
            raise ValueError('breeze46 expects Cassilly and packet donors')
        for folder in args.scene:
            path=modules/folder
            files=sorted(path.glob('scene*.npz')) if path.is_dir() else [path]
            if folder.rstrip('/')=='instanced_chaos' and not files:
                raise FileNotFoundError(f'No instance templates under {path}')
            for f in files:
                with np.load(f) as scene:
                    if breeze and folder=='architecture' and f.name=='scene_cassilly.npz':
                        scene=breeze.prepare(scene,self.receipt)
                    self.upload(self.slot(),scene,str(f.relative_to(root)))
            for f in sorted(path.glob('curves_*.npz')):
                label=str(f.relative_to(root))
                if label not in self.receipt['files']:
                    raise ValueError('Missing curve file in receipt '+label)
                with np.load(f,allow_pickle=False) as data:
                    self.receipt['curves'][label]=placement.upload(self.lib,self.slot(),data)
            if (path/'dynamic.py').exists():
                if folder=='hero_micro_props' or (folder in args.hair_motion and folder!='living_city'):
                    city=next(m for _,k,m in self.dynamic if k=='living_city')
                    os.environ['HERO36_ACTOR']=str(Path(city._engine.lib._name).resolve())
                    self.receipt['environment']['HERO36_ACTOR']=os.environ['HERO36_ACTOR']
                mod=breeze if folder=='breeze46' else load(folder,'dynamic')
                if folder=='organic_sheen':
                    if folder not in args.hair_motion:raise ValueError('Unkeyed moving hair')
                    grip=next(m for _,name,m in self.dynamic if name=='uncanny_life')
                    palm=getattr(grip,'grip_curves',None)
                    if palm is not None and not callable(palm):raise ValueError('Invalid dorsal curve provider')
                    mod.bind(city._engine,palm)
                if breeze and folder=='steamboats':breeze.flags(mod,self.receipt)
                if callable(getattr(mod,'frame',None)):self.dynamic.append((self.slot(),folder,mod))
                if callable(getattr(mod,'curves',None)):self.dynamic_curves.append((self.slot(),folder,mod))
                if not callable(getattr(mod,'frame',None)) and not callable(getattr(mod,'curves',None)):
                    raise ValueError('Missing frame(t) or curves(t) '+folder)
        keyed=set(args.hair_motion)
        missing=keyed-{name for _,name,_ in self.dynamic_curves}
        if missing or 'hero_micro_props' in keyed:
            raise ValueError(('expected cubic hair curve providers',sorted(keyed)))
        if 'organic_sheen' in keyed:
            providers=[name for _,name,_ in self.dynamic_curves if name!='hero_micro_props']
            if providers!=['organic_sheen'] or keyed!={'organic_sheen'}:
                raise ValueError(('exactly one combined moving hair provider expected',providers))
            self.receipt['hair_binding']=dict(provider='organic_sheen',motion_knots=3,grip=palm is not None,
                    actor_sha256=receipt.digest(city._engine.lib._name),
                    response='keratin.inl',events=['R','TT','TRT','higher orders'])
        self.verify_placements()
        placement.checkpoint(self)
        self.path=root/'director'/(args.name+'.receipt.json')
        receipt.loaded(root,self.receipt,self.fluids,self.dynamic+[x for x in self.dynamic_curves if not any(y[1]==x[1] for y in self.dynamic)])
        receipt.save(self.receipt,self.path)
        self.im=cp.empty((args.height,args.width,3),cp.float32)
    def verify_placements(self):
        # The #33 lot consists entirely of templates. Other roots may also
        # carry ordinary world-space geometry with no transforms.
        groups={}
        for row in self.receipt['geometry']:
            if 'instances' in row:
                folder,name=row['label'].rsplit('/',1)
                groups.setdefault(folder,{})[name]=row
        if 'instanced_chaos' in self.args.scene and 'modules/instanced_chaos' not in groups:
            raise ValueError('Missing #33 instance templates')
        for folder,templates in groups.items():
            key=folder+'/manifest.json'
            data=(root/key).read_bytes()
            stamp=self.receipt['files'][key]['sha256']
            if receipt.sha256(data).hexdigest()!=stamp:raise ValueError('Changed manifest '+key)
            catalog=json.loads(data)
            table={s['label'].rsplit('/',1)[1]:s for s in self.receipt['geometry'] if s['label'].rsplit('/',1)[0]==folder}
            if not catalog or set(catalog)!=set(table):
                raise ValueError('Template coverage '+key)
            if folder=='modules/instanced_chaos' and len(templates)!=len(table):
                raise ValueError('Expected #33 templates only')
            for name,ref in catalog.items():
                row=table[name]
                if (self.receipt['files'][row['label']]['sha256'],row.get('instances',1),row['triangles'])!=(
                        ref['sha256'],ref['instances'],ref['triangles']):
                    raise ValueError('Placement metadata mismatch '+row['label'])
            self.receipt.setdefault('instance_roots',{})[folder]=dict(manifest=stamp,templates=len(templates),
                placements=sum(s['instances'] for s in templates.values()),
                stored_triangles=sum(s['triangles'] for s in templates.values()),
                expanded_triangles=sum(s['expanded_triangles'] for s in templates.values()))
        if groups:
            census=self.receipt['instancing']
            count=sum(self.receipt.get('wind46',{}).values())
            assert count<=census['placements']
            census.update(matches_manifest=True,root_wind_count=count,
                          resident_child_count=census['placements']-count)
    def slot(self):
        self.id+=1;return self.id
    def upload(self,key,data,label,dyn=False):
        transforms=data.get('transforms') if data is not None and not dyn else None
        if not dyn and label.startswith('modules/instanced_chaos/') and transforms is None:
            raise ValueError((label,'missing instance transforms'))
        if transforms is not None:
            if (key<=0 or transforms.ndim!=3 or transforms.shape[1:]!=(3,4) or
                not 0<len(transforms)<=2147483647 or transforms.dtype!=np.float32):
                raise ValueError((label,'expected float32 transforms[N,3,4] with N>0'))
            transforms=np.ascontiguousarray(transforms)
            if not np.isfinite(transforms).all() or not (np.linalg.det(transforms[:,:,:3].astype(np.float64))>0).all():
                raise ValueError((label,'placements must be finite and right-handed'))
        faces=data['faces'] if data else None
        if faces is None or len(faces)==0:
            if transforms is not None:raise ValueError((label,'empty placement template'))
            self.lib.layer(key,0,0,None,None,None,None,None,1);return
        v=np.ascontiguousarray(data['vertices'],np.float32).reshape(-1,3)
        f=np.ascontiguousarray(faces,np.int32).reshape(-1,3)
        c=np.empty((len(f),4),np.uint8);c[:,:3]=data['colors'];c[:,3]=np.asarray(data['kinds']).ravel()
        if np.any(c[:,3]==11):raise ValueError(('mask glyph in geometry',label))
        if dyn and label=='terrain_levee':
            kinds=c[self.pool_face_count:,3]
            kinds[kinds==32]=37
        if dyn and label=='river_sim':
            c[c[:,3]==6,3]=38
        n=uv=None
        rest=data.get('uv')
        if rest is not None:
            uv=np.ascontiguousarray(rest,np.float32)
            assert uv.shape==(len(v),2) and np.isfinite(uv).all(),(label,uv.shape)
        normals=data.get('normals')
        if normals is not None:
            n=np.ascontiguousarray(normals,np.float32)
            if n.ndim==2:n=n[f]
            assert n.shape==(len(f),3,3)
        assert f.max()<len(v) and f.min()>=0 and np.isfinite(v).all(),label
        assert 11 not in c[:,3],label
        if not dyn:print(key,label,len(f),np.array([a.min() for a in v.T]),np.array([a.max() for a in v.T]),flush=True)
        if not dyn:
            self.receipt['geometry'].append(dict(label=label,key=key,triangles=len(f),kinds={int(k):int(v) for k,v in enumerate(np.bincount(c[:,3])) if v}))
        if dyn and label not in self.receipt['dynamic']:
            row=dict(key=key,vertices=len(v),triangles=len(f),kinds={int(k):int(t) for k,t in enumerate(np.bincount(c[:,3])) if t},normals=n is not None,rest=uv is not None)
            if uv is not None:
                row['uv_sha256']=receipt.sha256(uv).hexdigest()
                row['nondegenerate_charts']={}
                for kind in [14,21,22,23,24]:
                    if kind not in row['kinds']:continue
                    chart=uv[f[c[:,3]==kind]]
                    u,vv=(chart[:,1]-chart[:,0]).T,(chart[:,2]-chart[:,0]).T
                    row['nondegenerate_charts'][kind]=int(np.sum(np.abs(u[0]*vv[1]-u[1]*vv[0])>1e-13))
            self.receipt['dynamic'][label]=row
        if key==0:self.lib.trimYawl(len(v),len(f),ptr(v),ptr(f),ptr(c))
        else:self.lib.layer(key,len(v),len(f),ptr(v),ptr(f),ptr(c),ptr(n),ptr(uv),int(dyn))
        if transforms is not None:
            count=len(transforms)
            if self.lib.staticPlacements(key,count,ptr(transforms))!=count:
                raise RuntimeError((label,'static placement upload failed'))
            self.receipt['geometry'][-1].update(instances=count,expanded_triangles=count*len(f),
                transforms_sha256=receipt.sha256(transforms).hexdigest(),normals=n is not None,rest=uv is not None)
            species=Path(label).stem.split('_')
            if (label.startswith('modules/instanced_chaos/') and len(species)==3
                    and species[1] in ('sedge','bur','dock') and species[2] in ('0','1','2')):
                self.lib.herbLayer46.argtypes=[ci,ci]
                self.lib.herbLayer46.restype=None
                self.lib.herbLayer46(key,1 if species[1]=='sedge' else 2)
                self.receipt.setdefault('wind46',{})[label]=count
            totals=self.receipt.setdefault('instancing',dict(templates=0,placements=0,stored_triangles=0,expanded_triangles=0))
            totals['templates']+=1
            totals['placements']+=count
            totals['stored_triangles']+=len(f)
            totals['expanded_triangles']+=count*len(f)
            print('IAS',label,count,'placements',count*len(f),'logical triangles',flush=True)

    def _motion_keys(self,k):
        keys=self.args.keys
        for first,last,number in self.args.keyrange:
            if first<=k<=last:keys=number
        return keys

    def _segments(self,k):
        count=self.args.shutter
        for first,last,number in self.args.subframes:
            if first<=k<=last:count=number
        return count

    def _stage_next(self,idx,name,mod):
        # Only these four CPU modules own their returned arrays. No CUDA, fields,
        # contacts, curve uploads, mutable receipts or new plugins in the worker.
        nk=self._ahead_frame
        if nk is None or name not in ('living_city','architecture','uncanny_life','steamboats'):return
        keys=self._motion_keys(nk)
        if keys>1 and name in self.args.deform:
            tag=(idx,nk,keys,None)
            call=(deformation.gather,mod,nk,keys,self.args.integration_hz)
        elif name=='living_city':
            count=self._segments(nk)
            t=max(0,nk/24+(.5/count-.5)/self.args.integration_hz)
            tag=(idx,nk,0,t)
            call=(mod.frame,t)
        else:return
        if idx in self._ahead:raise RuntimeError(('unconsumed motion',idx))
        self._ahead[idx]=(tag,self._ahead_pool.submit(*call))

    def _take_motion(self,idx,k,keys,t=None):
        expected,future=self._ahead.pop(idx)
        if expected!=(idx,k,keys,t):raise RuntimeError(('shutter mismatch',expected,(idx,k,keys,t)))
        return future.result()

    def _ordered_frames(self,frames):
        from concurrent.futures import ThreadPoolExecutor
        from contextlib import nullcontext
        enabled=os.getenv('CINE_CITY_PREFETCH')=='1'
        if enabled and os.getenv('CINE_ASYNC_GATHER')=='1':
            # One producer and one pending result per participating layer. Motion
            # that failed the topology check must finish its fallback first.
            with ThreadPoolExecutor(max_workers=1) as pool:
                self._ahead_pool=pool
                self._ahead={}
                try:
                    for pos,k in enumerate(frames):
                        self._ahead_frame=frames[pos+1] if pos+1<len(frames) else None
                        yield k
                    if self._ahead:raise RuntimeError(('unused motion',list(self._ahead)))
                finally:
                    for _,job in self._ahead.values():job.cancel()
                    self._ahead_pool=self._ahead_frame=self._ahead=None
            return
        enabled=enabled and 'living_city' in self.args.deform and not self.args.hair_motion
        with (ThreadPoolExecutor(max_workers=1) if enabled else nullcontext()) as pool:
            self._pending_city=None
            try:
                for pos,k in enumerate(frames):
                    self._next_city=None
                    if pool is not None and pos+1<len(frames):
                        nk=frames[pos+1]
                        nk_count=self._motion_keys(nk)
                        if nk_count>1:self._next_city=(pool,nk,nk_count)
                    yield k
            finally:
                self._pending_city=None
                self._next_city=None

    def _shutter_parts(self,k,count):
        from concurrent.futures import ThreadPoolExecutor
        from contextlib import nullcontext
        keys=self._motion_keys(k)
        ahead=getattr(self,'_ahead',None)
        moving={}
        if keys>1:
            for idx,name,mod in self.dynamic:
                if name not in self.args.deform:continue
                if ahead is not None and idx in ahead:
                    past=self._take_motion(idx,k,keys)
                elif name=='living_city' and getattr(self,'_pending_city',None) is not None:
                    expected,planned,future=self._pending_city
                    self._pending_city=None
                    assert (expected,planned)==(k,keys)
                    past=future.result()
                    del future
                else:
                    past=deformation.gather(mod,k,keys,self.args.integration_hz)
                if past is None:continue
                if name not in self.receipt['dynamic']:
                    self.receipt['dynamic'][name]=deformation.record(idx,past)
                v,f,c,n,u=past
                self.lib.movingLayer(idx,keys,v.shape[1],len(f),ptr(v),ptr(f),ptr(c),ptr(n),ptr(u))
                moving[name]=keys
                del past,v,f,c,n,u
                if name=='living_city' and getattr(self,'_next_city',None) is not None:
                    pool,nk,nkeys=self._next_city
                    self._pending_city=(nk,nkeys,pool.submit(deformation.gather,mod,nk,nkeys,self.args.integration_hz))
        self.keyed=moving
        keyed_curves={folder:placement.moving_cubics(self.lib,key,mod,k,self.args.integration_hz)
                      for key,folder,mod in self.dynamic_curves if folder in self.args.hair_motion}
        city=next((mod for _,name,mod in self.dynamic if name=='living_city' and name not in moving),None)
        enabled=city is not None and count>1 and os.getenv('CINE_CITY_PREFETCH')=='1'
        def offset(i):
            return ((i+.5)/count-.5)/self.args.integration_hz
        def timestamp(i):
            return max(0,k/24+offset(i))
        # Only one CPU mesh may be ahead. CUDA, fields and layer uploads stay on the caller.
        context=nullcontext(self._ahead_pool if city is not None else None) if ahead is not None else (
            ThreadPoolExecutor(max_workers=1) if enabled else nullcontext())
        with context as pool:
            future=None
            for part in range(count):
                t=timestamp(part)
                self.rain40={}
                self.curve_state={folder:(keyed_curves[folder] if folder in keyed_curves else
                                          placement.upload(self.lib,key,mod.curves(t)))
                                  for key,folder,mod in self.dynamic_curves}
                for idx,name,mod in self.dynamic:
                    if name in moving:continue
                    if pool is not None and mod is city:
                        if ahead is not None and idx in ahead:
                            mesh=self._take_motion(idx,k,0,t)
                        else:
                            mesh=future.result() if future is not None else city.frame(t)
                        future=pool.submit(city.frame,timestamp(part+1)) if part+1<count else None
                        self.upload(idx,mesh,name,True)
                        del mesh
                    else:
                        mesh=contacts40.sample(mod,name,t,k,self.pool_face_count,self.events40,self.rain40)
                        self.upload(idx,mesh,name,True)
                if ahead is not None:
                    for idx,name,mod in self.dynamic:
                        # Never overlap two samples of an actor or read past a failed gather.
                        if part==(0 if name in moving else count-1):
                            self._stage_next(idx,name,mod)
                yield part,offset(part),t

    def render(self,k):
        args=self.args
        focus,radius=self.track[k,8:10]
        self.ocular.set(render_table(650 if args.pano else focus,radius))
        accum=cp.zeros_like(self.im)
        self.work=0
        segments=self._segments(k)
        assert args.samples%segments==0,(k,args.samples,segments)
        self.segments=segments
        self.medium=[]
        for part,offset,t in self._shutter_parts(k,segments):
            for idx,fn in self.motions:
                matrix=np.ascontiguousarray(fn(t),np.float32)
                self.lib.matrix(idx,ptr(matrix))
            fields=[mod.sample(t) if mod else None for mod in self.fluids]
            cp.cuda.runtime.deviceSynchronize()
            n=args.samples//segments
            self.lib.shoot(k,args.width,args.height,n,part*n,ptr(self.im),*(ptr(x) for x in fields),offset,segments)
            self.work+=self.lib.sampleMean()
            self.lib.radiometry(ptr(self.radiometry))
            nt=int(self.lib.sprayStats(ptr(self.spray_kinds)))
            field={'t':round(t,8),'spray_triangles':nt,'phases':self.spray_kinds.tolist()}
            if fields[0] is not None:
                river=self.fluids[0]
                field['hydro_w3_w4_w5_w152']=river.storage(fields[0])[river.AREA:river.AREA+153,3].get()[[3,4,5,152]].tolist()
            field['acceleration']=placement.checkpoint(self)
            if self.rain40:field['contact_source']=self.rain40
            if self.curve_state:field['curves']=self.curve_state
            self.medium.append(field)
            accum+=self.im
        accum/=segments
        rgb=accum.get()
        if args.linear or k in args.select:
            if not np.isfinite(rgb).all():raise FloatingPointError(k)
            saved=root/'director'/f'{args.name}-{k:04d}.npy'
            np.save(saved,rgb)
            self.receipt['outputs'][saved.name]=receipt.desc(saved)
        white=self.radiometry if np.all(self.radiometry>0) else [1.1005,1.00597,.91916]
        # Adaptation uses one row in twelve. Preserve full row width for identical float reductions.
        self.mean=float(adapt(luminous_y(visible(rgb[::12],white)),row_step=1))
        self.observer=None
        if args.display=='observer':
            import appearance
            self.gain=2.**args.exposure
            self.observer=appearance.description(white,self.mean)
            return appearance.project(rgb,white,self.mean,16 if args.deep else 8,args.exposure,int(os.getenv('CINE_DISPLAY_THREADS','1')))
        self.gain=float((.125/(.015+self.mean))**.215*1.26*2.**args.exposure)
        return daylight(rgb,k,16 if args.deep else 8,args.exposure,white,self.mean)
def options(argv=None):
    p=argparse.ArgumentParser()
    for arg,d in [('width',1280),('height',720),('base',3),('quality',1),('samples',48),('shutter',1),('start',192),('length',1),('crf',14)]:
        p.add_argument('--'+arg,type=int,default=d)
    p.add_argument('--scatter',type=int,choices=(0,1,2),default=1,help='Opaque surface response: 0 SS control, 1 reciprocal Kulla-Conty, 2 Smith walk moments')
    p.add_argument('--no-glass-guide',action='store_true')
    p.add_argument('--wave-variance',type=int,choices=(0,1,2),default=0,
                   help='0 resolved field, 1 restore unrepresented slope variance, 2 flow and gust response')
    p.add_argument('--adaptive',type=float,default=0,help='Target deviation after display normalization, 0 disables adaptive sampling.')
    p.add_argument('--integration-hz',type=float,choices=(48.,72.,96.,120.,144.,480.),default=48.)
    p.add_argument('--keys' ,type=int,default=1)
    p.add_argument('--deform',nargs='+',default=['living_city','uncanny_life','hero_sculpt_v2','steamboats','architecture'])
    p.add_argument('--hair-motion',action='append',default=[],metavar='FOLDER',help='Three-key cubic hair providers in --scene')
    p.add_argument('--keyrange',nargs=3,type=int,action='append',default=[],metavar=('FIRST','LAST','COUNT'))
    p.add_argument('--subframes',nargs=3,type=int,action='append',default=[],metavar=('FIRST','LAST','COUNT'))
    p.add_argument('--floor',type=int,default=8,help='Minimum independent samples per temporal segment')
    p.add_argument('--name',default='study')
    p.add_argument('--stills',nargs='*',type=int)
    p.add_argument('--scene',nargs='*',default=[])
    p.add_argument('--fields',nargs='*',default=[])
    p.add_argument('--include',nargs='+',default=[])
    p.add_argument('--linear',action='store_true')
    p.add_argument('--compare',nargs=2,type=int,metavar=('FIRST','COUNT'))
    p.add_argument('--select',nargs='+',type=int,default=[])
    p.add_argument('--destination',type=Path)
    p.add_argument('--seed',type=int,default=18480924)
    p.add_argument('--pano',nargs=3,type=float,metavar=('WEST','EAST','UP'))
    p.add_argument('--deep',action='store_true',help="16-bit RGB, export PNG stills or HEVC Main 10")
    p.add_argument('--exposure',type=float,default=0.)
    p.add_argument('--display',choices=('legacy','observer'),default='observer')
    p.add_argument('--sound')
    p.add_argument("--track")
    args=p.parse_args(argv)
    args.scene=list(dict.fromkeys(args.scene+args.include))
    assert args.samples%args.shutter==0 and args.floor>=2
    assert 0<args.samples<=8192
    if args.destination:args.destination=str(args.destination.resolve())
    return args
def run():
    args=options()
    start=time.time()
    film=Film(args)
    print('Startup',time.time()-start,flush=True)
    if args.compare:
        a,b=args.compare
        from copy import copy
        alt=copy(args);alt.start=a;alt.length=b;alt.name=args.name+f'-{a}';alt.compare=None;alt.sound=None
        encode(alt,film,start)
    encode(args,film,start)
def encode(args,film,start):
    dest=(Path(args.destination) if args.destination else root/'previews')/args.name
    video=None
    if args.length>1 and not args.stills:
        cmd=['ffmpeg','-hide_banner','-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgb48le' if args.deep else 'rgb24','-s',f'{args.width}x{args.height}','-r','24','-i','-']
        if args.sound:
            a=args.start*2000;b=a+2000*args.length
            cmd+=['-i',str(root/args.sound),'-map','0:v:0','-map','1:a:0','-af',f'atrim=start_sample={a}:end_sample={b},asetpts=PTS-STARTPTS','-c:a','aac','-b:a','320k','-movie_timescale','48000']
        fmt='yuv420p10le' if args.deep else 'yuv420p'
        cmd+=['-vf','scale=out_color_matrix=bt709:flags=accurate_rnd+full_chroma_int,format='+fmt,'-color_primaries','bt709','-colorspace','bt709','-color_trc','iec61966-2-1']
        if args.deep:cmd+=['-c:v','libx265','-preset','medium','-tag:v','hvc1','-x265-params','log-level=error:pools=12:frame-threads=3:repeat-headers=1:aq-mode=3']
        else:cmd+=['-c:v','libx264','-preset','fast']
        cmd+=['-crf',str(args.crf),'-movflags','+faststart',str(dest)+'.mp4']
        video=subprocess.Popen(cmd,stdin=subprocess.PIPE)
    for k in film._ordered_frames(args.stills or range(args.start,args.start+args.length)):
        now=time.time()
        a=film.render(k)
        if video:video.stdin.write(memoryview(np.ascontiguousarray(a)).cast('B'))
        film.receipt['frames'][k]={'seconds':round(time.time()-now,4),'exposure_white':film.radiometry.tolist(),'shutter_samples':film.segments,'hydrodynamics':film.medium,'motion_keys':film.keyed,'mean_paths':round(film.work,4),'angular_log_average':film.mean,'gain':film.gain,'observer':film.observer,'rgb_sha256':receipt.sha256(a).hexdigest()}
        if not video or k in [args.start,args.start+args.length-1,*args.select] or k%120==0:
            quick=(a>>8).astype(np.uint8) if args.deep else a
            assert cv2.imwrite(f'{dest}-{k:04d}.jpg',quick[:,:,::-1],[1,97])
            if args.deep and not video:
                assert cv2.imwrite(f'{dest}-{k:04d}.png',a[:,:,::-1],[cv2.IMWRITE_PNG_COMPRESSION,2])
            jpg=Path(f'{dest}-{k:04d}.jpg')
            film.receipt['outputs'][jpg.name]=receipt.desc(jpg)
            receipt.save(film.receipt,film.path)
        if not video or k%12==0:print(k,round(time.time()-now,4),round(time.time()-start,2),'spp',round(film.work,1),'light',film.radiometry.round(5),flush=True)
    if video:
        video.stdin.close()
        if video.wait():raise RuntimeError('encoding failed')
        path=Path(str(dest)+'.mp4')
        film.receipt['outputs'][path.name]=receipt.desc(path)
    receipt.save(film.receipt,film.path)
if __name__=='__main__':run()
