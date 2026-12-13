"""Regenerate full-view daylight response comparisons from linear renders."""
from pathlib import Path
import json,numpy as np,cv2
from correspondence import bounded,convert,measure
from daylight import encode,output
from concurrent.futures import ThreadPoolExecutor
dir=Path(__file__).resolve().parents[1]
path=dir.parent/'previews'
def pair(s):
    pin,name,frame=s
    frame=int(frame)
    folder=dir/pin/'director'
    v=json.loads((folder/(name+'.receipt.json')).read_text())['frames'][str(frame)]
    white=np.array(v['exposure_white'])
    mean=v['angular_log_average']
    rgb=np.load(folder/f'{name}-{frame:04}.npy')
    plates=[output(rgb,frame,white=white,mean=mean)]
    for match in ('JCh','JMh'):
        a=convert(rgb,measure(white,mean,match))
        b=bounded(a)
        plates.append(encode(b,8))
    def stamp(a,t):
        cv2.putText(a,str(t),(10,22),0,.55,(0,0,0),4,cv2.LINE_AA)
        cv2.putText(a,str(t),(10,22),0,.55,(255,255,255),1,cv2.LINE_AA)
        return a
    return np.concatenate([stamp(cv2.resize(a,(480,270),interpolation=cv2.INTER_AREA),lab) for a,lab in zip(plates,[f'{frame} control','JCh','JMh'])],1)
if __name__=='__main__':
    import sys
    shots=[s.split(':') for s in sys.argv[1:]] or [('pulse','pike',k) for k in [10,460,620,864,1177,1344]]
    cv2.setNumThreads(1)
    with ThreadPoolExecutor(4) as pool:comparison=np.concatenate(list(pool.map(pair,shots)))
    cv2.imwrite(str(path/'correspondence.jpg'),comparison[:,:,::-1],[1,98])
