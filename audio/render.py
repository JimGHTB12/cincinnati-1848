"""Render source-clock binaural tracks or an explicit permutation of full takes."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import os
import numpy as np
from space import HERE, Camera, SR
from score import Score,GROUPS
import recast

CACHE=HERE/'.working'
SYNTHESIS=('wave.cpp','microflow.py','recast.py','freight.py','freight.json','volume.py','basin.py','primary.npz','coils.npz','probes.cpp','prepare.py','pressure.py','deck.py','rolling.py','soles.py','sources.py','space.py','score.py','weather.py','ears.py',
           'screens.py','relief.py','contact_sound.py','coach.py','skiff.py','messenger.py','district.py','liquid.py','voices.py','swash.py','pedestrians.py','steam.py')
INPUTS=('bell_locations.json','weather_deck.json','usgs_3dep_elev_m.npy','dem_metadata.json','street_contacts.csv','street_positions.npz','porter_stance.npz','swallow_tracks.csv','flight.json','team0_impacts.csv','team1_impacts.csv','assemblyC.json','sourceC.csv','assemblyB.json','world_contract_v7.json','contacts.py','hoofbeats.csv','ground_contacts.csv',
        'ride.csv','footfalls.csv','porter.csv','observer_heels.csv','observer_pressure.csv','rut_stats.json','hull.csv','probes.csv','probe_levels.csv',
        'probe_levels.json','screens.csv','relief.json','basin22.npz','adams22.npz','rack.json','drive.json','pinion.csv','shoreline_120.npz','shoreline_120.json',
        'footprints.json','berths.json','house_emitters.json','household_flues.json','packet_emitters.json','waterlines.json')+recast.edition_inputs()+tuple(
        'turn3b/'+name+suffix+'.csv' for name in ('pressure','flank','cuff','crests') for suffix in ('','_384'))

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def signature(camera,cam):
    return dict(camera=sha(camera),order=cam.order,
                synthesis={p:sha(HERE/p) for p in SYNTHESIS},
                inputs={p:sha(HERE/'inputs'/p) for p in INPUTS})

def destination(order):
    if order=='source':return HERE/'edits'/'source'
    return HERE if not order else HERE/'edits'/'-'.join(map(str,order))

def generate(camera,names,order=None,cache=CACHE):
    cache.mkdir(parents=True,exist_ok=True)
    cam=Camera(camera,order=order)
    spec=signature(camera,cam)
    sc=Score(cam)
    for name in names:
        before=time.monotonic()
        sc.track(name)
        sc.info={}
        getattr(sc,name)()
        if not np.all(np.isfinite(sc.y)):
            raise ValueError('Non-finite pressure in '+name)
        path=cache/(name+'.npy')
        temp=cache/(name+'.part')
        with temp.open('wb') as f:
            np.save(f,sc.y,allow_pickle=False)
        os.replace(temp,path)
        record=dict(events=sc.events,info=sc.info,spec=spec,sha256=sha(path))
        temp.write_text(json.dumps(record))
        os.replace(temp,cache/(name+'.json'))
        sc.events=[]
        print('elapsed %.1f s'%(time.monotonic()-before),flush=True)
    return cam

def cached(name,cache=CACHE):
    return np.load(cache/(name+'.npy'),mmap_mode='r',allow_pickle=False)

def verified(camera,cam,cache):
    spec=signature(camera,cam)
    for name in GROUPS:
        record=json.loads((cache/(name+'.json')).read_text())
        if spec!=record.get('spec') or sha(cache/(name+'.npy'))!=record.get('sha256'):
            raise ValueError('Stale or mixed '+name+' track. Run a full render before publishing.')
        yield record

def report(cam,cache=CACHE):
    shots=[]
    for n in cam.order:
        a,b,_=cam.takes[n]
        offset=cam.shifts[a]
        shots.append((round((a+offset)*SR),round((b+offset)*SR)))
    print('%15s'%('RMS dB')+' '.join('%5gs'%(a/SR) for a,b in shots)+'   peak')
    for name in GROUPS:
        if not (cache/(name+'.npy')).exists():continue
        y=cached(name,cache)
        print('%15s'%name,*['%6.1f'%(10*np.log10(np.mean(y[a:b]**2)+1e-12)) for a,b in shots],
              '%6.1f'%(20*np.log10(np.max(abs(y))+1e-12)))

def default_camera():
    return HERE/'inputs/cabinet.csv'

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--camera',type=Path,default=default_camera())
    parser.add_argument('--only',nargs='*',choices=GROUPS)
    parser.add_argument('--order',type=lambda x:'source' if x=='source' else list(map(int,x.split(','))),
                        help='Original shot IDs separated by commas, or source for acquisition order')
    parser.add_argument('--proof',action='store_true',help='Leave pressure arrays in the working cache')
    args=parser.parse_args()
    root=destination(args.order)
    cache=root/'.working'
    camera=generate(args.camera,GROUPS if args.only is None else args.only,args.order,cache)
    report(camera,cache)
    if not args.proof:
        from mixdown import publish
        publish(args.camera,camera,root)
