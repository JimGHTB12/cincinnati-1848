"""Batch controlled comparisons. Geometry, libraries, macros and inputs stay fixed."""
from time import monotonic,time
import csv,json,os,shlex,sys
from copy import deepcopy
from pathlib import Path
import numpy as np
import cupy as cp
from film import Film,encode,options,ptr,receipt,root
def run(fn):
    config=json.loads(Path(fn).read_text())
    base=shlex.split(config['options'])
    start=time()
    movie=None
    for item in config['batch']:
        args=options(base+shlex.split(item))
        print('Pass',args.name,flush=True)
        if movie is None:
            movie=Film(args)
            fixed=deepcopy(movie.receipt)
            print('Startup',time()-start,flush=True)
        else:
            assert (args.scene,args.fields,args.quality,args.base)==(movie.args.scene,movie.args.fields,movie.args.quality,movie.args.base)
            movie.args=args
            movie.lib.materialModes(args.scatter,int(not args.no_glass_guide))
            movie.lib.waterVariance(args.wave_variance)
            movie.lib.opticalMode(movie.room_mask,1./args.integration_hz)
            movie.track=np.ascontiguousarray(np.loadtxt(root/'director'/args.track,skiprows=1,delimiter=','),np.float32)
            movie.track[:,9]=np.where(movie.track[:,9]<=.00170,movie.track[:,9],.00129)
            movie.lib.cameraTable(ptr(movie.track))
            movie.lib.capture(*(args.pano or [0,0,0]),ptr(movie.net),ptr(movie.ocular),args.seed)
            movie.lib.adaptive(args.adaptive,args.floor)
            movie.im=cp.empty((args.height,args.width,3),cp.float32)
            movie.receipt=deepcopy(fixed)
            movie.receipt['settings']=vars(args)
            for file in (args.track and (root/'director'/args.track),args.sound and (root/args.sound)):
                if file:movie.receipt['files'][str(file.relative_to(root))]=receipt.desc(file)
            movie.path=root/'director'/(args.name+'.receipt.json')
        begin=monotonic()
        encode(args,movie,start)
        print('Batch elapsed',args.name,round(monotonic()-begin,3),flush=True)
if __name__=='__main__':run(sys.argv[1])
