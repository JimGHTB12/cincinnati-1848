from pathlib import Path
import cv2,json,numpy as np
from concurrent.futures import ThreadPoolExecutor
import daylight as source
import appearance as cam
P=Path(__file__).resolve().parents[1]
def proof(label):
    name,f=label
    loc=P/'brook'/'director'
    a=np.load(loc/f'{name}-{f:04}.npy')
    r=json.loads((loc/f'{name}.receipt.json').read_text())['frames'][str(f)]
    mean=r['angular_log_average'];white=r['exposure_white']
    out=[source.output(a,f,white=white,mean=mean)]
    for dim,wh in ((False,.86),(True,.86),(True,.69)):
        out.append(source.encode(cam.display(a,white,mean,dim,wh),8))
    print(f,[tuple([round(float(v),1) for v in np.percentile(e@cam.Y,[5,50,95,99])]) for e in out])
    grid=np.hstack([cv2.resize(im,(368,207),interpolation=cv2.INTER_AREA) for im in out])
    return grid
cv2.setNumThreads(1)
targets=[('grip',37)]+[('brook',f) for f in [104,420,620,850,1177,1329]]+[('rutC',1052)]
with ThreadPoolExecutor(4) as pool: grid=np.vstack(list(pool.map(proof,targets)))
cv2.imwrite(str(P.parent/'previews/surround.jpg'),grid[:,:,::-1],[1,97])
