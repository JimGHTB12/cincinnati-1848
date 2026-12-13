"""OptiX diagnostic. The camera hardware is read only, partitioned in memory."""
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
C=np.array([291.03803765,19.95193926,510.65785363])
Q=np.array([[-.88304248,.14152327,.44744513],[.12624169,.98993493,-.06396774],[-.45199449,0,-.89202073]])
def local(v):return (v.astype('d')-C)@Q.T*1000.
def load():
    with np.load(ROOT.parent/'architecture/scene_newport.npz') as data:return dict(data)
if __name__=='__main__':
    m=load()
    print({k:v.shape for k,v in m.items()})
    v=local(m['vertices'])
    x,y,z=v.T
    r=np.hypot(y,z)
    ids=np.where((abs(x)<8)&(r<21))[0]
    for g in np.split(ids,np.where(np.diff(ids)>1)[0]+1):
        if len(g)>5:print(g[0],g[-1],len(g),v[g].min(0).round(3),v[g].max(0).round(3),r[g].max())
import importlib.util

def source(path):
    spec=importlib.util.spec_from_file_location('stage06',path/'dynamic.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

arch_root=ROOT.parent/'architecture'
if 'def rack(' not in (arch_root/'dynamic.py').read_text():
    arch_root=arch_root/'.cache'/'switch'
arch=source(arch_root)
