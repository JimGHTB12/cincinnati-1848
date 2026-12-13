"""Encode a bracket from the recorded linear transport and white reference."""
import json,cv2,sys,numpy as np
import appearance
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def rerender(tree,name):
    p=root/tree/'director'
    info=json.loads((p/(name+'.receipt.json')).read_text())
    o=root.parent/'previews'
    for k,v in info['frames'].items():
        n=f'{int(k):04}'
        save=o/f'{name}D-{n}.jpg'
        if save.exists():continue
        rgb=np.load(p/(name+'-'+n+'.npy'))
        x=appearance.project(rgb,v['exposure_white'],v['angular_log_average'],8,workers=8)
        assert cv2.imwrite(str(save),x[:,:,::-1],[1,97])
if __name__=='__main__':rerender(*sys.argv[1:])
