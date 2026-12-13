"""Capture native RGB48 exposures in simulation order, independent of edit order.

All scenes are evaluated at the original source clock. An accepted block
includes exact hashes of the framebuffer bytes, the lossless container, the
camera schedule and every dependency actually loaded. A restart reuses only
matching, already decoded blocks. The muxer consumes chunks.json and exactly
one final edit-order PCM master.
"""
import argparse, contextlib, hashlib, json, os, shlex, shutil, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from receipt import digest

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FPS=24
SHOTS=(0,60,192,408,480,504,552,744,936,1016,1104,1248,1440)
ENC='gbrp16le'
RAW='rgb48le'

def require(ok,*why):
    if not ok:raise RuntimeError(why)

def stable(x):
    return json.dumps(x,separators=(',',':'),sort_keys=True,allow_nan=False).encode()

def commit(path,data):
    """Atomic marker on the same volume as the bitstream."""
    p=path.with_suffix(path.suffix+'.part')
    with p.open('wb') as f:
        f.write(stable(data)+b'\n')
        f.flush()
        os.fsync(f.fileno())
    p.replace(path)

def intervals(n=24,selected=None):
    require(isinstance(n,int) and 1<=n<=96,n)
    if selected is not None:
        s=list(selected)
        require(s==sorted(set(s)) and len(s)>0 and 0<=s[0]<=s[-1]<1440,'invalid source list')
        # A panel excerpt can cross a cut, an exposure change, or both.
        # Keep those boundaries and the time map explicit even at 24 Hz.
        start=s[0]
        for k,t in zip(s,s[1:]+[1440]):
            if t!=k+1 or t in SHOTS or t==start+n:
                yield start,k+1
                start=t
        return
    for a,b in zip(SHOTS,SHOTS[1:]):
        for i in range(a,b,n):yield i,min(i+n,b)

def witness(path):
    w=json.loads(path.read_text())
    require(w['map_sha256']==digest(ROOT/'director/sourceC.csv') and
            w['fps']==24 and w['hz']==48000,'panel timebase')
    route=np.loadtxt(ROOT/'director/sourceC.csv',dtype=int,skiprows=1,delimiter=',')
    src=route[:,1].tolist()
    require(len(src)==len(set(src))==1440,'source sequence')
    frames=[];prev=0
    cuts=np.flatnonzero(np.diff(route[:,2]))+1
    require(cuts.tolist()==w['cuts_master'],'stale cut map')
    spans=[]
    for i,row in enumerate(w['clips']):
        a,b=row['master']
        require(prev<=a<b<=1440 and row['clip']==i and
                row['witness']==[len(frames),len(frames)+b-a] and
                row['pcm48_master']==[2000*a,2000*b],'edit clock',row)
        got=[k for lo,hi in row['source'] for k in range(lo,hi)]
        require(got==src[a:b],'wrong source in edit span',row)
        frames+=got
        spans.append((a,b));prev=b
    require(len(frames)==len(set(frames))==w['frames'] and 250<=len(frames)<=300 and
            w['samples']==2000*len(frames) and sorted(frames)==w['source_frames'],
            'wrong witness size or source set')
    require(all(any(a<=t-6 and b>=t+6 for a,b in spans) for t in cuts),'cut shortened')
    require({50,850,1177,1344}<=set(frames),'required reference views')
    return w

def decoded(path,w,h):
    """Use rawvideo muxer hashes to include every byte of every channel."""
    cmd=['ffmpeg','-v','error','-nostdin','-xerror','-threads','3','-i',str(path),
         '-map','0:v:0','-filter_threads','2','-vsync','0','-vf','format='+RAW,
         '-c:v','rawvideo','-threads','2','-pix_fmt',RAW,'-f','framehash','-hash','sha256','-']
    output=subprocess.check_output(cmd,text=True)
    result=[]
    for row in output.splitlines():
        if row.startswith('#') or not row.strip():continue
        stream,dts,pts,duration,count,key=map(str.strip,row.split(','))
        require((int(stream),int(dts),int(pts),int(duration),int(count))==
                (0,len(result),len(result),1,w*h*6),path,'timeline',row)
        result.append(key)
    require(result,path,'no frames')
    return result

class Block:
    """One synchronous writer. Validation can run during the following block."""
    def __init__(self,root,lo,hi,w,h,signature):
        self.lo,self.hi,self.w,self.h=lo,hi,w,h
        self.signature=signature
        self.file=root/f'source-{lo:04d}-{hi:04d}.mkv'
        self.ok=self.file.with_suffix('.json')
        self.tmp=self.file.with_suffix('.partial.mkv')
        self.encoder=None
        self.records=[]

    def begin(self):
        require(not self.ok.exists(),self.ok,'completed block')
        # Reserve adequate free space for the active block even if compression
        # is ineffective. Never remove unrelated data to reclaim space.
        require(shutil.disk_usage(self.file.parent).free>2**30+(self.hi-self.lo)*self.w*self.h*7,
                'capture volume too full',self.file)
        cmd=['ffmpeg','-v','error','-nostdin','-xerror','-y','-filter_threads','2',
             '-f','rawvideo','-pixel_format',RAW,'-video_size',f'{self.w}x{self.h}',
             '-framerate',str(FPS),'-i','pipe:0','-map','0:v:0','-an','-c:v','ffv1',
             '-threads','4','-level','3','-g','1','-slices','16','-slicecrc','1',
             '-pix_fmt',ENC,'-color_range','pc','-color_primaries','bt709',
             '-color_trc','iec61966-2-1','-colorspace','rgb',str(self.tmp)]
        self.encoder=subprocess.Popen(cmd,stdin=subprocess.PIPE)
        return self

    def feed(self,k,array,data):
        require(self.lo+len(self.records)==k and k<self.hi,k,self.lo,self.hi)
        require(array.shape==(self.h,self.w,3) and array.dtype==np.dtype('<u2') and
                array.flags.c_contiguous,'need contiguous RGB48LE',array.dtype,array.shape)
        raw=memoryview(array).cast('B')
        key=hashlib.sha256(raw).hexdigest()
        require(self.encoder.stdin.write(raw)==len(raw),'short write',k)
        self.records.append(dict(data,source=k,rgb_sha256=key))

    def finish(self):
        require(self.hi-self.lo==len(self.records),self.file,'short block')
        self.encoder.stdin.close()
        require(self.encoder.wait()==0,'lossless encoding failed',self.tmp)
        self.encoder=None

    def abort(self):
        if self.encoder is not None:
            with contextlib.suppress(BrokenPipeError):self.encoder.stdin.close()
            self.encoder.wait()
            self.encoder=None

    def validate(self):
        hashes=decoded(self.tmp,self.w,self.h)
        require(hashes==[x['rgb_sha256'] for x in self.records],'failed native comparison',self.file)
        with self.tmp.open('rb') as src:os.fsync(src.fileno())
        self.tmp.replace(self.file)
        entry=dict(start=self.lo,end=self.hi,path=str(self.file.resolve()),sha256=digest(self.file),
                   size=self.file.stat().st_size,rgb_sha256=hashes)
        commit(self.ok,dict(signature=self.signature,frames=self.records,chunk=entry))
        return entry

    def existing(self):
        if not self.ok.exists():return None
        info=json.loads(self.ok.read_bytes())
        require(info['signature']==self.signature,'scene changed',self.ok)
        d=info['chunk']
        require((d['start'],d['end'])==(self.lo,self.hi) and d['path']==str(self.file.resolve())
                and d['size']==self.file.stat().st_size and digest(self.file)==d['sha256'],
                'capture altered',self.file)
        require([x['source'] for x in info['frames']]==list(range(self.lo,self.hi)) and
                [x['rgb_sha256'] for x in info['frames']]==d['rgb_sha256'],'receipt mismatch',self.ok)
        return d

def header(w,h,signature,entries):
    return dict(width=w,height=h,fps=FPS,pix_fmt=ENC,raw_format=RAW,signature=signature,
                chunks=sorted(entries,key=lambda e:e['start']))

def record(movie,seconds):
    return dict(seconds=round(seconds,5),exposure_white=movie.radiometry.tolist(),
                integration_hz=movie.args.integration_hz,shutter_samples=movie.segments,
                hydrodynamics=movie.medium,motion_keys=movie.keyed,
                mean_paths=round(movie.work,4),angular_log_average=movie.mean,
                gain=movie.gain,observer=movie.observer)

def release(support,master_hash):
    """Check the exact moving reel, four original views and their HD sources."""
    proofs=Path(support['proof'])
    movie=Path(support['movie'])
    proof=json.loads(proofs.read_bytes())
    hd=Path(support['witness_capture'])
    src=json.loads((hd/'source.json').read_bytes())
    require(not proof['synthetic_fixture'] and len(proof['frames'])==300 and
            proof['audio_identical'] and proof['audio_frames']==600000 and
            proof['master_sha256']==support['master_sha256']==master_hash and
            digest(movie)==proof['movie_sha256']==support['av_sha256'] and
            proof['manifest_sha256']==digest(hd/'chunks.json') and
            proof['source_map_sha256']==digest(ROOT/'director/sourceC.csv') and
            proof['assembly_sha256']==digest(ROOT/'director/assemblyC.json') and
            proof['witness_sha256']==digest(ROOT/'director/witness.json'),
            'unverified moving A/V or time map')
    approved={str(x['source']):x['sha256'] for x in proof['stills']}
    require(set(approved)=={'50','850','1177','1344'} and len(proof['stills'])==4 and
            all(digest(movie.parent/x['name'])==x['sha256'] for x in proof['stills']),
            'four original views required')
    require(set(support['votes'])=={'19','30','51'} and
            all(v['decision']=='yes' and v['av_sha256']==support['av_sha256'] and
                v['stills']==approved and bool(v['evidence']) for v in support['votes'].values()),
            'missing independent decisions')
    return src['inputs']

def selected_ranges(all_ranges,selection):
    """Filter canonical whole intervals without touching Film options or clocks.
    Range ends are exclusive. Selectors are deliberately outside the run hash.
    Remote and local workers publish the same absolute canonical source names.
    """
    ranges=list(all_ranges)
    if selection is None:return ranges
    if selection.startswith('@'):
        data=json.loads(Path(selection[1:]).read_bytes())
        if isinstance(data,dict):data=data['blocks']
        require(isinstance(data,list) and all(isinstance(q,list) and len(q)==2 and
                all(type(k)==int for k in q) for q in data),'bad blocks list')
        request=[tuple(q) for q in data]
    else:
        request=[tuple(int(k) for k in r.split(':')) for r in selection.split(',')]
    require(request and len(set(request))==len(request),'empty or duplicate range')
    require(set(request)<=set(ranges),'noncanonical range',sorted(set(request)-set(ranges)))
    return sorted(request)

def run(config,target,selection=None,inspect32=False):
    from film import Film,options
    j=json.loads(config.read_text())
    args=options(shlex.split(j['options']))
    require(args.deep and args.display=='observer' and args.track=='cabinet.csv','invalid capture',args)
    require(args.quality==3 and not args.pano,'physical quality contract',args)
    require(not (args.stills or args.compare or args.select or args.linear or args.sound),
            'capture always silent source order',args)
    w,h=args.width,args.height
    master=(config.parent/j['master']).resolve()
    master_hash=digest(master)
    require(master_hash==j['master_sha256'],'unregistered audio master',master)
    require((w,h) in [(1920,1080),(3840,2160)],'native formats only',w,h)
    selected=None
    if w==1920:
        require(selection is None,'HD review must be one integrated run')
        schedule=witness(config.parent/j['witness'])
        require(digest(config.parent/j['witness'])==j['witness_sha256'],'changed review edit')
        require(args.samples>=160 and not args.adaptive,'uniform native approval reel',args)
        selected=schedule['source_frames']
    if w==3840:
        require('witness' not in j and not args.adaptive and args.samples>=160,
                'uniform UHD sampler pending independent adaptive verification')
        authorized=release(json.loads((config.parent/j['release']).read_bytes()),master_hash)
    require(os.getenv('CINE_VERIFY_BUILD')=='1' and os.getenv('CINE_VRAM_STRICT')=='1','integrity checks required')
    target.mkdir(exist_ok=True,parents=True)
    require(digest(ROOT/'director/assemblyC.json').startswith('2409c45c8767') and
            digest(ROOT/'director/sourceC.csv').startswith('f4d8e4f4eef3') and
            digest(ROOT/'director/cabinet.csv').startswith('f3c7ed89da72'),'camera or edit changed')
    ranges=selected_ranges(intervals(j.get('block',24),selected),selection)
    args.start,args.length=0,1440
    movie=Film(args)
    inputs={k:movie.receipt[k] for k in ('files','build','settings','environment')}
    if w==3840:
        for key in ('files','build','environment'):
            require(stable(authorized[key])==stable(inputs[key]),'HD approval belongs to a different build',key)
        ignore={'name','width','height','destination','samples','floor','adaptive'}
        def immutable(a):return {k:v for k,v in a.items() if k not in ignore}
        require(stable(immutable(authorized['settings']))==stable(immutable(inputs['settings'])),
                'motion or lighting settings differ from approval')
    inputs['capture']=j
    signature=hashlib.sha256(stable(inputs)).hexdigest()
    if inspect32:
        require(w==1920 and selected is not None and not (target/'source.json').exists(),'diagnostic before first HD capture only')
        from crest_check import inspect
        inspect(movie,signature,ROOT.parent/'records/crest',ROOT.parent.parent/'previews')
        require(hashlib.sha256(stable(inputs)).hexdigest()==signature,'inspection changed settings')
        require(vars(args)==inputs['settings'] and args.samples==160,'inspection did not restore state')
    index=target/'source.json'
    if index.exists():
        require(json.loads(index.read_bytes())['signature']==signature,'different run in this folder',target)
    else:commit(index,dict(inputs=inputs,signature=signature,width=w,height=h,block=j.get('block',24),
                           master_sha256=master_hash,pix_fmt=ENC,raw_format=RAW,fps=FPS))
    blocks=[Block(target,a,b,w,h,signature) for a,b in ranges]
    if selection is not None:
        require(not (target/'chunks.json').exists(),'cannot shard a complete capture')
        commit(target/'selection.json',dict(signature=signature,blocks=ranges))
    good=[];todo=[]
    for b in blocks:
        entry=b.existing()
        if entry:good.append(entry)
        else:todo.append(b)
    print('Loaded',len(good),'remaining',len(todo),signature,flush=True)
    # Consume consecutive intervals at a single shutter period. No prefetch
    # across a rate change, since that would evaluate the wrong motion keys.
    todo_starts={b.lo:b for b in todo}
    pending=None
    with ThreadPoolExecutor(max_workers=1) as pool:
        for a,z,hz in ((0,60,144.),(60,408,48.),(408,480,96.),(480,504,480.),(504,552,96.),(552,1440,48.)):
            args.integration_hz=hz
            movie.lib.opticalMode(movie.room_mask,1./hz)
            frames=[k for b in todo if a<=b.lo<z for k in range(b.lo,b.hi)]
            active=None
            try:
                for k in movie._ordered_frames(frames):
                    if k in todo_starts:active=todo_starts[k].begin()
                    t=time.monotonic()
                    rgb=movie.render(k)
                    require(np.isfinite(movie.work) and movie.work>=(159.999),k,movie.work)
                    active.feed(k,rgb,record(movie,time.monotonic()-t))
                    del rgb
                    print('Source',k,'seconds',round(time.monotonic()-t,3),'hz',hz,'spp',movie.work,flush=True)
                    if k+1==active.hi:
                        active.finish()
                        if pending is not None:good.append(pending.result())
                        pending=pool.submit(active.validate)
                        active=None
                        commit(target/'geometry.json',dict(signature=signature,
                               **{k:v for k,v in movie.receipt.items() if k not in inputs and k!='frames'}))
            finally:
                if active is not None:active.abort()
        if pending is not None:good.append(pending.result())
    report=header(w,h,signature,good)
    if selected is not None:
        report.update(witness_sha256=j['witness_sha256'],witness=schedule['version'])
    require(digest(master)==master_hash,'soundtrack changed',master)
    report['master_sha256']=master_hash
    require([(e['start'],e['end']) for e in report['chunks']]==[(b.lo,b.hi) for b in blocks],'missing intervals')
    commit(target/('chunks.json' if selection is None else 'shard.json'),report)
    print('Lossless frames complete',sum(len(x['rgb_sha256']) for x in good),signature,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('config',type=Path)
    p.add_argument('destination',type=Path)
    p.add_argument('--inspect32',action='store_true',help='Four HD diagnostic stills before the review capture')
    p.add_argument('--blocks',help='UHD, complete source ranges such as 0:24,48:60, or @ranges.json')
    p.add_argument('--list-blocks',action='store_true',help='Check ranges and exit without device initialization')
    a=p.parse_args()
    if a.list_blocks:
        cfg=json.loads(a.config.read_bytes())
        require('witness' not in cfg,'list UHD blocks only')
        print(json.dumps(selected_ranges(intervals(cfg.get('block',24)),a.blocks)))
    else:
        run(a.config.resolve(),a.destination.resolve(),a.blocks,a.inspect32)
