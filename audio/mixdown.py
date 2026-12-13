"""Transparent sum, ITU-R BS.1770 gating, intersample peaks, TPDF 24-bit."""
import json
import os
import numpy as np
from scipy import signal
import soundfile as sf
from space import HERE,SR,N,C,TEMP,RH,PRESSURE,WIND,Camera,ramp
from score import GROUPS, ACTIVE, OPTIONS
import cues
from render import cached, CACHE, sha, verified, signature

TRIM=dict(breeze=-6.9,river=-16.7,yawl=-12.3,timber=-11.6,pinion=-16.3,apparatus=-44.,
          street=-15.35,footsteps=-24.8,life=-15.8,bronze=-22.5,steam=-30.9,packet_vents=-11.7,
          whistle=-37.1,chime=-40.1,two_oclock=-30.8)

def loudness(y):
    filters=np.array([[1.53512485958697,-2.69169618940638,1.19839281085285,
                       1,-1.69065929318241,.73248077421585],
                      [1,-2,1,1,-1.99004745483398,.99007225036621]])
    k=signal.sosfilt(filters,y,axis=0)
    e=np.mean(k[:len(k)//4800*4800].reshape(-1,4800,2)**2,axis=1).sum(axis=1)
    e=np.convolve(e,np.ones(4)/4,'valid')
    a=e[e>10**((-70+.691)/10)]
    if not len(a):return None
    return float(-.691+10*np.log10(np.mean(a[a>np.mean(a)*.1])))

def truepeak(y):
    return float(20*np.log10(np.max(np.abs(signal.resample_poly(y,4,1,axis=0,window=('kaiser',10.))))+1e-12))

def trimmer():
    t=np.arange(N)/SR
    f=(ramp(t/.41)*ramp((60-t)/.64)).astype('f')
    return f[:,None]

def premix(cache=CACHE):
    fade=trimmer()
    tracks={name:cached(name,cache)*fade*np.float32(10**(db/20)) for name,db in TRIM.items()}
    mix=sum(tracks[name] for name in ACTIVE)
    p=truepeak(mix)
    l=loudness(mix)
    # Keep the pressure reference stable between camera revisions. A quieter
    # event or a more distant source need not raise every other city sound.
    db=min(-24-l,-2.-p,30.75)
    print('Premaster',round(l,2),'LUFS',round(p,2),'dBTP. Gain',round(db,2),flush=True)
    return tracks,np.float32(10**(db/20))

def master(cache=CACHE):
    tracks,g=premix(cache)
    for name in tracks:tracks[name]*=g
    y=sum(tracks[name] for name in ACTIVE)
    return tracks,y

def write_wav(path,x,subtype='FLOAT'):
    temp=path.with_suffix('.part')
    if not np.isfinite(x).all():
        raise ValueError('Non-finite pressure in '+path.name)
    if subtype=='FLOAT':
        # libsndfile's optional PEAK metadata includes local wall time.
        # Emit deterministic IEEE-float RIFF bytes without that timestamp.
        from scipy.io import wavfile
        wavfile.write(temp,SR,np.ascontiguousarray(x,'f'))
    else:
        if np.max(abs(x))>=1:raise ValueError('PCM would clip in '+path.name)
        if subtype=='PCM_24':
            # Integer input uses the high 24 bits. Quantize only once, here.
            words=np.rint(x*2**23)
            if words.max()>8388607:raise ValueError('Positive full scale in '+path.name)
            x=words.astype(np.int32)<<8
        sf.write(temp,x,SR,format='WAV',subtype=subtype)
    os.replace(temp,path)

def stats(y):
    level=loudness(y)
    return dict(lufs_i=round(level,2) if level is not None else None,dBTP=round(truepeak(y),2))

def dither(y):
    rng=np.random.default_rng(1848)
    # Round the exact 24-bit words before the I/O library can round to
    # an intermediate 32-bit integer on its own.
    return np.rint(y.astype(float)*2**23+rng.random(y.shape)-rng.random(y.shape))*2**-23

def publish(camera,cam,root=HERE):
    cache=root/'.working'
    metadata=list(verified(camera,cam,cache))
    tracks,g=premix(cache)
    for name in tracks:tracks[name]*=g
    y=sum(tracks[name] for name in ACTIVE)
    (root/'stems').mkdir(exist_ok=True)
    (root/'options').mkdir(exist_ok=True)
    spec=signature(camera,cam)
    info=dict(fps=24,frames=1440,sample_rate=SR,sample_frames=N,channels=['left','right'],
              camera_sha256=spec['camera'],camera_name=camera.name,stem_sum=list(ACTIVE),
              gain_db=TRIM,master=stats(y),seed=18480924,options=list(OPTIONS),
              global_gain_db=round(float(20*np.log10(g)),6),master_fade_s=[.41,.64],
              samples_per_frame=2000,reference='source emission clock and edited reception clock',
              output_sha256={p:sha(HERE/p) for p in ('render.py','mixdown.py','cues.py')},
              input_sha256=spec['inputs'],engine_sha256=spec['synthesis'],order=cam.order,
              weather=dict(temp_C=TEMP,RH_pct=RH,kPa=PRESSURE,
              sound_speed_mps=C,wind_mps=WIND.tolist()),stems={},events=[],shots=[])
    for m in metadata:info['events'].extend(m['events'])
    for name,x in tracks.items():
        path=root/('stems' if name in ACTIVE else 'options')/(name+'.wav')
        write_wav(path,x)
        info['stems'][name]=dict(path=str(path.relative_to(root)),sha256=sha(path),**stats(x))
    write_wav(root/'mix.wav',y)
    write_wav(root/'master24.wav',dither(y),'PCM_24')
    for i in cam.order:
        a,b,_=cam.takes[i]
        shift=cam.shifts[a]
        begin,end=a+shift,b+shift
        info['shots'].append(dict(shot=i,source_start=a,source_end=b,start=begin,end=end,
                                   start_sample=round(begin*SR),stop_sample=round(end*SR),
                                   first_frame=round(24*begin),stop_frame=round(24*end),
                                   **stats(y[round(begin*SR):round(end*SR)])))
    cues.write(cam,info,root)
    f=cam.frame_map
    np.savetxt(root/'source_map.csv',np.column_stack((f,f[:,:2]*2000)),delimiter=',',fmt='%d',
               header='master_frame,source_frame,shot,master_sample,source_sample',comments='')
    info['files']={name:sha(root/name) for name in ['mix.wav','master24.wav','cue_sheet.csv','source_map.csv']}
    (root/'manifest.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info['master'],info['shots'])

if __name__=='__main__':
    tracks,y=master()
    print(stats(y))
    np.save(CACHE/'proof.npy',y)
