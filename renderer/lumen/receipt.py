"""Provenance of loaded libraries, input meshes, fields, shader build and output."""
from pathlib import Path
from hashlib import sha256
import time,os,json,ctypes
from concurrent.futures import ThreadPoolExecutor
def digest(p):
    with open(p,'rb') as f:
        h=sha256()
        while block:=f.read(2**21):h.update(block)
    return h.hexdigest()
def desc(p):return {'size':p.stat().st_size,'sha256':digest(p)}
def files(root,used):
    chosen=sorted(set(p.resolve() for p in used if p.is_file()))
    with ThreadPoolExecutor(8) as pool:
        return {str(p.relative_to(root) if p.is_relative_to(root) else p):v for p,v in zip(chosen,pool.map(desc,chosen))}
def audit(root,src,args):
    m=root/'modules'
    used={root/'director'/f for f in ['deltas.json','assemblyC.json','sourceC.csv','run.json']}
    used.update((root/'director'/'materials').glob('*.cuh'))
    used.update([src/'renderer.so',src/'ray.ptx',root/'director'/args.track,root/'director'/'world_contract.json',src/'walk.raw',root/'director'/'camera.bin'])
    if args.sound:used.add(root/args.sound)
    used.update(p for p in src.glob('*') if p.suffix in ('.h','.py','.cuh','.cu','.inl','.sha256') or p.name=='Makefile')
    for name in set(args.scene+args.fields):
        path=m/name
        if not path.is_dir():continue
        for p in path.glob('*'):
            if not p.is_file():continue
            if p.suffix in ('.hpp','.cpp','.cuh','.cu') or (p.name.startswith(('scene','curves_')) and p.suffix=='.npz') or p.name in ('bridge36.py','bearing36.py','painter_local.npz','props.so','liblife39.so','sockets.txt','valley.bin','valley.json','retina.py','inputs.py','stage.json','front17.json','skyline.json','row06.json','transfer37.json','transfer37.npz','dynamic.py','contacts.py','engine.py','fields.py','yawl.npz','day.txt','day.json','berths.json','inputs.json','cloth_rest.npz','drift.npz','entries.npy','shore.bin','linen.npy','tenders.py','tenders.npz','skiffs.npz','messenger.npz','messenger240.npz','line_samples.npz','line_samples240.npz','cast.bin','cast.json','cast_history.csv','emissions.json','slap.bin','waterlines.json','footprints.json','emitters.json','cast.txt','cast.npy','apparatus.py','active.json','outlets.json','manifest.json','splash.npz','street.json','household_flues.json','swash.bin'):
                used.add(p)
    used.update([m/'terrain_levee/data/rut_envelope.npz',m/'terrain_levee/data/contact.npy',m/'terrain_levee/data/rut_response.npz',m/'terrain_levee/data/prints.npz',m/'terrain_levee/data/ky_swash.npz',m/'terrain_levee/data/street_mm.npy',m/'terrain_levee/data/street_contact.json'])
    for folder in ('hero_sculpt','hero_sculpt_v2','micro_displacement','water_micro','uncanny_life','photoreal_lighting',
                   'organic_sheen','photoreal_humans','xpbd_cloth_equine','splash_caustics','volumetric_life','optical_sensor',
                   'instanced_chaos','granular_ground','hero_micro_props','arch_interiors_glass'):
        for ext in ('*.hpp','*.cuh','*.inl'):used.update((m/folder).glob(ext))
    used.update((m/'xpbd_cloth_equine').glob('*.bin'))
    used.update((root/'director'/'actor4b').glob('*.json'))
    # Include every changed actor input, even an auxiliary table used only
    # from C++. Explicit paths keep scratch and downloaded files out.
    runtime=root/'director/crest-inputs.json'
    if runtime.exists():
        used.add(runtime)
        for name,h in json.loads(runtime.read_bytes())['inputs'].items():
            p=root/name
            if p.resolve()!=p or not p.is_relative_to(root) or not p.is_file() or digest(p)!=h:
                raise RuntimeError(('changed supplemental input',name))
            used.add(p)
    return {'created_utc':time.strftime('%FT%TZ',time.gmtime()),'settings':vars(args),
        'environment':{k:os.getenv(k) for k in ['ATM_PROFILE','ATM_QUALITY','OMP_NUM_THREADS','CINE_COMPACT_STATIC','CINE_FREE_STAGING','CINE_DISPLAY_THREADS','CINE_TRACE_TIMES','CINE_CITY_PREFETCH','CINE_ASYNC_GATHER','ATM_VEIL','ATM_LIBRARY','ATM_AOD550','LIVING_CITY_THREADS','HERO36_ACTOR','CINE_GLINT_REPORT','CINE_GUIDE_GLASS']},
        'files':files(root,used),'dynamic':{},'frames':{},'outputs':{}}
def loaded(root,summary,fluids,dynamic):
    libraries=[p.LIBRARY for p in fluids if p]
    for idx,folder,p in dynamic:
        if folder=='hero_micro_props':
            lib,actor,bundle=p.resources()
            libraries.extend((Path(lib._name),Path(actor._name)))
            summary['painter_binding']=dict(host=Path(lib._name).name,cast=Path(actor._name).name,
                    segments=len(bundle['starts']),actor_sha256=digest(actor._name))
        if folder in ("uncanny_life","hero_sculpt_v2"):libraries.append(Path(p.kernel()._name))
        for attr in ('lib','city'):
            lib=getattr(p,attr,None)
            if isinstance(lib,ctypes.CDLL):libraries.append(Path(lib._name))
        module=getattr(p,'_engine',None)
        if module is not None and hasattr(module,'lib'):libraries.append(Path(module.lib._name))
    # A fibre source tied to a previous cast must fail even if the two
    # versions share the same exported function names and dimensions.
    if any(folder=='hero_micro_props' for _,folder,_ in dynamic):
        actors={Path(p).resolve() for p in libraries if Path(p).name.startswith('city_')}
        if len(actors)!=1 or not next(iter(actors)).is_relative_to(root):
            raise ValueError(('inconsistent moving cast',actors))
    summary['loaded']=files(root,libraries)
    summary['curve_inputs']={p:v for p,v in summary['files'].items()
        if Path(p).name.startswith('curves_') and p.endswith('.npz')}
    summary['files'].update(summary['loaded'])
    if fluids[1]:
        summary['atmosphere']={'size':fluids[1]._bytes(),'quality':int(os.getenv('ATM_QUALITY','1')),'profile':os.getenv('ATM_PROFILE','day')}
def save(summary,path):
    stage=path.with_suffix('.partial')
    stage.write_text(json.dumps(summary,indent=2))
    stage.replace(path)
