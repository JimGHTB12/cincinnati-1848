"""Assemble Cabinet C from verified source-order FFV1 chunks and one edit-order WAV.
python3 conform.py chunks.json MASTER.wav output.mp4
All operations are CPU-only. The original PCM and every source chunk remain unmodified.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile
import time
from fractions import Fraction
from contextlib import contextmanager
for _var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_var]='1'
os.environ['CUDA_VISIBLE_DEVICES']=''
import numpy as np
import soundfile as sf

FPS, RATE, FRAMES = 24, 48000, 1440
ORDER=((408,552,4),(552,744,5),(744,936,6),(936,1016,7),(1016,1104,10),
       (1104,1248,8),(0,60,1),(60,192,2),(192,408,3),(1248,1440,9))
MAP=[(k,shot) for a,b,shot in ORDER for k in range(a,b)]
FF=['ffmpeg','-hide_banner','-loglevel','error','-nostdin','-xerror','-filter_threads','1']
PROBE=['ffprobe','-v','error','-of','json']
FORMATS={(1920,1080):'h264',(3840,2160):'hevc'}
PCM_SAMPLES=FRAMES*RATE//FPS
MAP_HASH='f4d8e4f4eef3196e7cb1b985317e664e3e67200ed766744141501a2e860ed5eb'
ASSEMBLY_HASH='2409c45c87674bf1ddaa927e0d53f7431a83e404aceb2b7f36efa311218ba81b'
def require(ok,*why):
    if not ok:raise ValueError(' '.join(map(str,why)))
def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def datahash(x):return hashlib.sha256(x).hexdigest()
def stat(path):
    s=Path(path).stat()
    return (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns)
def read_json(p):return json.loads(Path(p).read_text())
def probe(path,*options):
    return json.loads(sp.check_output([*PROBE,*options,str(path)]))
def check_map(csv_path,assembly_path):
    require(sha(csv_path)==MAP_HASH,'Cabinet C source map mismatch',csv_path)
    require(sha(assembly_path)==ASSEMBLY_HASH,'Cabinet C assembly mismatch',assembly_path)
    assembly=read_json(assembly_path)
    shots=assembly['shots']
    require([(v['source_start'],v['source_stop'],v['shot']) for v in shots]==list(ORDER),'shot list changed')
    with Path(csv_path).open() as f:
        r=csv.reader(f);next(r)
        rows=[tuple(map(int,row)) for row in r]
    require(len(rows)==FRAMES and sorted(k for k,shot in MAP)==list(range(FRAMES)),'bad time map')
    require(rows==[(i,k,shot,i*2000,k*2000) for i,(k,shot) in enumerate(MAP)],'C time map differs')
def topology(doc):
    require(doc['fps']==FPS,'expected 24 fps')
    items=doc['chunks']
    next_start=0
    paths=set()
    bounds={0}
    for q in items:
        a,b,p=q['start'],q['end'],Path(q['path'])
        require(type(a) is int and type(b) is int and a==next_start and a<b<=FRAMES,'gap, overlap or out-of-order chunk',a,b)
        require(p.is_absolute() and p.resolve() not in paths,'path duplicated or not absolute',p)
        paths.add(p.resolve());bounds.add(b)
        if 'rgb_sha256' in q:
            require(isinstance(q['rgb_sha256'],list) and len(q['rgb_sha256'])==b-a,'RGB hash count',a)
        next_start=b
    require(next_start==FRAMES,'incomplete 1440-frame take')
    require({0,408,1248,1440}<=bounds,'chunk crosses an edit permutation boundary')
    ordered=sorted(items,key=lambda q:(q['start']>=1248, q['start']<408, q['start']))
    require([k for q in ordered for k in range(q['start'],q['end'])]==[k for k,s in MAP],'invalid edit permutation')
    return ordered
def preflight(doc,wav,mode):
    w,h=doc['width'],doc['height']
    require(type(w) is int and type(h) is int and w>0 and h>0,'invalid raster')
    ordered=topology(doc)
    info=sf.info(wav)
    require(info.format in ('WAV','WAVEX','RF64') and info.subtype=='PCM_24' and
            info.samplerate==RATE and info.channels==2 and info.frames==PCM_SAMPLES,'expected 60s PCM24 stereo 48000 Hz',info)
    audio_hash=sha(wav)
    if doc.get('master_sha256'):require(audio_hash==doc['master_sha256'],'wrong soundtrack')
    chunks=[]
    for q in ordered:
        p=Path(q['path']);a=q['start'];n=q['end']-a
        stamp=stat(p);digest=sha(p)
        if 'sha256' in q:require(digest==q['sha256'],'chunk hash mismatch',p)
        z=probe(p,'-show_streams','-show_packets','-show_entries',
                'stream=codec_name,codec_type,pix_fmt,width,height,r_frame_rate,avg_frame_rate,time_base,color_range,color_transfer:packet=pts,flags')
        streams=z.get('streams',[])
        require(len(streams)==1 and streams[0]['codec_name']=='ffv1','expected video-only FFV1',p)
        v=streams[0]
        require(v['pix_fmt']=='gbrp16le' and (v['width'],v['height'])==(w,h),'expected full-depth planar RGB',p,v)
        require(v.get('color_range') in (None,'unknown','pc') and v.get('color_transfer') in (None,'unknown','iec61966-2-1'),'incompatible RGB tags',p,v)
        require(Fraction(v['avg_frame_rate'])==FPS or Fraction(v['r_frame_rate'])==FPS,'bad chunk rate',v)
        packets=z.get('packets',[])
        require(len(packets)==n and not any('C' in k.get('flags','') for k in packets),'corrupt or wrong frame count',p,n,len(packets))
        tb=Fraction(v['time_base']); pts=[int(x['pts'])*tb for x in packets]
        # Matroska commonly stores integer milliseconds. Validate the individual sample instants.
        require(all(abs(t-pts[0]-Fraction(i,FPS))<=tb for i,t in enumerate(pts)),'chunk timestamps drift',p)
        require(all(b>a for a,b in zip(pts,pts[1:])),'non-increasing PTS',p)
        chunks.append(dict(path=str(p),start=a,end=a+n,sha256=digest,stamp=stamp,
                           rgb_sha256=q.get('rgb_sha256')))
    return chunks, audio_hash
def decoder(path,pix='rgb48le'):
    return [*FF,'-threads','1','-i',str(path),'-map','0:v:0','-an','-fps_mode','passthrough',
            '-c:v','rawvideo','-threads:v','1','-pix_fmt',pix,'-f','rawvideo','pipe:1']
def encoder(out,w,h,wav,mode,threads):
    hevc=mode=='hevc'
    pix='yuv420p10le' if hevc else 'yuv420p'
    # Transfer is already sRGB. Convert primaries-preserving RGB to limited-range BT.709 YCbCr once.
    scale=('scale=in_range=full:out_range=limited:out_color_matrix=bt709:'
           'flags=accurate_rnd+full_chroma_inp+full_chroma_int+error_diffusion:sws_dither=ed,format='+pix+',setsar=1')
    enc=(['-c:v','libx265','-tag:v','hvc1','-crf','10','-x265-params',
          f'log-level=error:pools=none:frame-threads={min(threads,4)}:aq-mode=3:repeat-headers=0']
         if hevc else ['-c:v','libx264','-crf','9','-profile:v','high'])
    return [*FF,'-n','-f','rawvideo','-pix_fmt','rgb48le','-video_size',f'{w}x{h}',
            '-framerate','24','-i','pipe:0','-i',str(wav),'-map','0:v:0','-map','1:a:0',
            '-map_metadata','-1','-map_chapters','-1','-vf',scale,*enc,'-threads:v',str(threads),
            '-preset','medium','-color_range','tv','-colorspace','bt709','-color_primaries','bt709',
            '-color_trc','iec61966-2-1','-fps_mode','passthrough','-c:a','aac','-threads:a','1',
            '-b:a','320k','-movie_timescale','48000','-video_track_timescale','24000',
            '-movflags','+faststart',str(out)]
@contextmanager
def child(command,**kw):
    # Close both ends even on a bad frame or an encoder failure.
    proc=sp.Popen(command,**kw)
    try:
        yield proc
    except BaseException:
        proc.kill();proc.wait()
        raise
    finally:
        if proc.stdout:proc.stdout.close()
        if proc.stdin and not proc.stdin.closed:proc.stdin.close()
    if proc.wait()!=0:raise RuntimeError('codec failed on '+str(command[-1]))
def fill(stream,dst):
    view=memoryview(dst)
    while view:
        k=stream.readinto(view)
        require(k,'unexpected end of raw frame')
        view=view[k:]
def signature(buf,w,h):
    # 96×54 block means. Centre-spaced taps avoid depending on one noisy pixel.
    x=np.frombuffer(buf,dtype='<u2').reshape(h,w,3)
    sw,sh=w//96,h//54
    require(sw>=2 and sh>=2 and w==96*sw and h==54*sh,'unsupported aspect')
    dx,dy=max(1,sw//6),max(1,sh//6)
    return (x.reshape(54,sh,96,sw,3)[:,dy//2::dy,:,dx//2::dx,:]
              .mean(axis=(1,3),dtype=np.float32)/257.)
def deliver(chunks,pipe,w,h,diagnostic=False):
    buf=bytearray(w*h*6)
    source=[];proxies=[];seen=set()
    for q in chunks:
        p=q['path']
        require(stat(p)==q['stamp'],'chunk mutated before read',p)
        with child(decoder(p),stdout=sp.PIPE) as reader:
            for j,k in enumerate(range(q['start'],q['end'])):
                fill(reader.stdout,buf)
                digest=datahash(buf)
                if q['rgb_sha256'] is not None:
                    require(digest==q['rgb_sha256'][j],'capture/FFV1 RGB mismatch',p,k)
                require(digest not in seen,'duplicate input frame',k)
                seen.add(digest)
                i=len(source);want,shot=MAP[i]
                require(k==want,'wrong frame at',i,k,want)
                proxies.append(signature(buf,w,h))
                if pipe is not None:
                    written=pipe.write(buf)
                    require(written==len(buf),'incomplete encoder write')
                source.append({'frame':i,'source_frame':k,'shot':shot,'rgb_sha256':digest})
            require(not reader.stdout.read(1),'extra raw frames',p)
        require(stat(p)==q['stamp'],'chunk mutated during read',p)
        if not diagnostic:print('Frames assembled',len(source),'of',FRAMES,flush=True)
    require(len(source)==FRAMES,'assembly short')
    return source,np.array(proxies)

def verify_video(movie,w,h,mode,source,reference,diagnostic=False):
    streams=probe(movie,'-show_streams','-show_format')
    require(len(streams['streams'])==2,'expected exactly one image and audio stream')
    v,a=streams['streams']
    require((v['codec_name'],v['width'],v['height'])==(mode,w,h),'video codec or geometry',v)
    require(v['pix_fmt']==('yuv420p10le' if mode=='hevc' else 'yuv420p'),'bad decoded pixel type',v['pix_fmt'])
    require(v['codec_tag_string']==('hvc1' if mode=='hevc' else 'avc1'),'wrong codec tag')
    require([v.get(key) for key in ('color_range','color_space','color_primaries','color_transfer')]==
            ['tv','bt709','bt709','iec61966-2-1'],'wrong color signal')
    require(Fraction(v['avg_frame_rate'])==FPS and int(v['nb_frames'])==FRAMES,'wrong frame count/rate')
    require(a['codec_name']=='aac' and a['channels']==2 and int(a['sample_rate'])==RATE,'bad sound')
    for stream in (v,a):
        require(int(stream['start_pts'])==0 and int(stream['duration_ts'])*Fraction(stream['time_base'])==60,'stream time base or duration',stream['codec_name'])
    require(Fraction(streams['format']['duration'])==60,'bad container duration')
    timing=probe(movie,'-select_streams','v:0','-show_packets','-show_entries','packet=pts,dts,duration,flags')['packets']
    pts=[int(x['pts'])*Fraction(v['time_base']) for x in timing]
    require(sorted(pts)==[Fraction(i,FPS) for i in range(FRAMES)],'output packet presentation order')
    require(all('C' not in x.get('flags','') and int(x['duration'])*Fraction(v['time_base'])==Fraction(1,FPS) for x in timing),'bad video packet duration')
    require(all(int(y['dts'])>int(x['dts']) for x,y in zip(timing,timing[1:])),'non-increasing DTS')
    # Raw ffmpeg decoding uses the tagged limited-range Rec.709 matrix. Compare to full-range capture.
    cmd=decoder(movie)
    buf=bytearray(w*h*6)
    seen=set();err=[];cut_err=[]
    with child(cmd,stdout=sp.PIPE) as proc:
        for i,row in enumerate(source):
            fill(proc.stdout,buf)
            decoded=datahash(buf)
            require(decoded not in seen,'duplicate decoded frame',i)
            seen.add(decoded)
            rgb=signature(buf,w,h)
            delta=np.abs(rgb-reference[i])
            mae=float(delta.mean())
            row['decoded_rgb48_sha256']=decoded
            row['proxy_mae_codes']=round(mae,5)
            err.append(mae)
            if i and MAP[i-1][1]!=MAP[i][1]:
                cut_err.append({'frame':i,'first_mae':round(mae,5),'prev_source_mae':round(float(abs(rgb-reference[i-1]).mean()),5)})
            # These are integrity diagnostics. Visual acceptance belongs to the independent panel.
            require(np.isfinite(mae) and mae<8.,'unexpected frame/color mismatch',i,mae)
        require(not proc.stdout.read(1),'extra decoded video')
    require(len(seen)==FRAMES,'decoded count')
    return {'codec':mode,'width':w,'height':h,'fps':FPS,'pixels':v['pix_fmt'],'transfer':v['color_transfer'],
            'video_bps':v.get('bit_rate'),'audio_bps':a.get('bit_rate'),'output_frames':len(seen),'seconds':60,
            'mean_proxy_mae_codes':float(np.mean(err)),'max_proxy_mae_codes':max(err),'max_error_frame':int(np.argmax(err)),
            'shot_changes':cut_err,'exact_video_pts':True}
def channel_check(x,y):
    # FFT cross-correlation, normalized by the full energy in a single interval.
    nx=np.linalg.norm(x);ny=np.linalg.norm(y)
    if nx<1.e-8 or ny<1.e-8:return None
    n=1<<(len(x)*2-2).bit_length()
    r=np.fft.irfft(np.conj(np.fft.rfft(x,n))*np.fft.rfft(y,n),n)
    i=int(r.argmax());lag=i if i<n//2 else i-n
    return (lag,round(float(r[i]/(nx*ny)),7))
def verify_audio(movie,wav):
    expected,sr=sf.read(wav,dtype='float64',always_2d=True)
    raw=sp.check_output([*FF,'-threads','1','-i',str(movie),'-map','0:a:0','-f','f32le','pipe:1'])
    samples=np.frombuffer(raw,'<f4').reshape(-1,2)
    pad=len(samples)-PCM_SAMPLES
    require(sr==RATE and expected.shape==(PCM_SAMPLES,2),'master changed')
    require(0<=pad<1024,'unexpected AAC padding',pad)
    y=samples[:PCM_SAMPLES].astype(np.float64)
    require(np.isfinite(y).all(),'nonfinite decoded audio')
    rows=[];channels=[]
    for i in range(60):
        sl=slice(i*RATE,(i+1)*RATE)
        rows.append([channel_check(expected[sl,c],y[sl,c]) for c in (0,1)])
    for c in (0,1):
        x=expected[:,c]
        energy=np.linalg.norm(x)
        require(energy>1.e-6,'empty master channel',c)
        corr=float(x@y[:,c]/energy/np.linalg.norm(y[:,c]))
        require(corr>.95,'audio differs from master',c,corr)
        channels.append(round(corr,7))
    # A low-pressure interval at a cut can be almost silent. Report all windows
    # and enforce lag for those with a well-supported correlation peak.
    measured=[a for row in rows for a in row if a is not None and a[1]>.95]
    require(len(measured)>0 and all(a[0]==0 for a in measured),'unexpected per-second audio lag')
    return {'sample_frames':PCM_SAMPLES,'priming_compensated':True,'decoder_tail_samples':pad,
            'rms_correlation_zero_lag':channels,'lag_corr_per_second':rows,'verified_channel_seconds':len(measured),
            'true_sample_peak_abs':float(abs(y).max()),'sample_rate':RATE}
def execute(manifest,wav,out,threads=2,*,fixture_mode=None,verify_existing=False):
    t=time.monotonic()
    manifest,wav,out=map(lambda p:Path(p).resolve(),(manifest,wav,out))
    report=out.with_suffix('.verified.json')
    require(out.suffix.lower()=='.mp4','destination must be MP4')
    require(verify_existing==out.exists(),'verification needs an existing file; encoding requires a fresh destination',out)
    require(not report.exists(),'report already exists',report)
    fingerprint=sha(manifest);doc=read_json(manifest)
    w,h=doc['width'],doc['height']
    mode=fixture_mode or FORMATS.get((w,h))
    require(mode in ('h264','hevc'),'expected 1920×1080 or 3840×2160')
    require(1<=threads<=16,'worker count')
    require(doc.get('raw_format')=='rgb48le' and doc.get('pix_fmt')=='gbrp16le','FFV1 RGB48 contract')
    require(all('sha256' in q and 'rgb_sha256' in q for q in doc['chunks']),'missing capture digests')
    chunks,audio_hash=preflight(doc,wav,mode)
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent,prefix='.cincinnati-') as tmp:
        target=out if verify_existing else Path(tmp)/out.name
        if verify_existing:
            rows,refs=deliver(chunks,None,w,h,fixture_mode)
        else:
            with child(encoder(target,w,h,wav,mode,threads),stdin=sp.PIPE) as enc:
                rows,refs=deliver(chunks,enc.stdin,w,h,fixture_mode)
                enc.stdin.close()
        elapsed=time.monotonic()-t
        video=verify_video(target,w,h,mode,rows,refs,fixture_mode)
        audio=verify_audio(target,wav)
        require(sha(manifest)==fingerprint and sha(wav)==audio_hash,'capture manifest or WAV changed during mux')
        require(all(stat(q['path'])==q['stamp'] for q in chunks),'source changed')
        result={'schema':1,'synthetic_fixture':bool(fixture_mode),'status':'engineering checks only',
                'movie':str(out),'movie_sha256':sha(target),'bytes':target.stat().st_size,
                'manifest':str(manifest),'manifest_sha256':fingerprint,'audio_reference':str(wav),
                'audio_sha256':audio_hash,'source_map_sha256':MAP_HASH,'assembly_sha256':ASSEMBLY_HASH,
                'conform_script_sha256':sha(__file__),'ffmpeg':sp.check_output(['ffmpeg','-version'],text=True).splitlines()[0],
                'source_chunks':[{k:q[k] for k in ('start','end','sha256','path')} for q in chunks],
                'video':video,'audio':audio,'frames':rows,'assembly_s':round(elapsed,3),
                'total_seconds':round(time.monotonic()-t,3)}
        log=Path(tmp)/report.name
        log.write_text(json.dumps(result,indent=1)+'\n')
        # Linking within the destination directory publishes complete files without clobbering existing work.
        for p in (target,log):
            with p.open('rb') as f:os.fsync(f.fileno())
        if not verify_existing:os.link(target,out)
        os.link(log,report)
        fd=os.open(out.parent,os.O_RDONLY)
        try:os.fsync(fd)
        finally:os.close(fd)
    print('Verified',out.name,result['movie_sha256'],video['output_frames'],audio['rms_correlation_zero_lag'],result['total_seconds'],flush=True)
    return result
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('manifest','wav','output'):parser.add_argument(arg,type=Path)
    parser.add_argument('--threads',type=int,default=2)
    parser.add_argument('--timeline',type=Path,default=Path.cwd()/'director',help='directory containing sourceC.csv and assemblyC.json')
    parser.add_argument('--verify-existing',action='store_true',help='verify an existing MP4 without encoding')
    args=parser.parse_args()
    check_map(args.timeline/'sourceC.csv',args.timeline/'assemblyC.json')
    execute(args.manifest,args.wav,args.output,args.threads,verify_existing=args.verify_existing)
if __name__=='__main__':main()
