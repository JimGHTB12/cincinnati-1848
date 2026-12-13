"""Run offline on #13's new mono dry export for each paired throw."""
import argparse,json
import numpy as np
from pressure import ROOT,kernels,sp,SR
from volume import HITS

def prepare(file,cam):
    with np.load(file,allow_pickle=False) as dry:
        events=json.loads(dry['json'].item())['events']
        for label,key in HITS.items():
            rec,=[r for r in events if r['source']==label]
            source=np.array(rec['xyz_start'])
            start=rec['emission_s']
            t,ir,probe=kernels(cam,start,len(dry[rec['key']])/SR,source)
            pose=np.column_stack(cam.pose(cam.takes[4][2],t))
            np.savez_compressed(ROOT/(key+'.npz'),time=t,scattered=ir,probe=probe,
                                xyz=source,start=start,pose=pose)
            print(label,source,ir.shape,abs(ir).max(),np.argmax(abs(ir),axis=2)[:2]/48,flush=True)
            if key=='primary' and (ROOT/'proof/mesh.csv').exists():
                baseline=np.loadtxt(ROOT/'proof/mesh.csv',delimiter=',',skiprows=1)[:,1:3].T
                print('vs module calibration, old throw',np.max(abs(probe-baseline)),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('dry',nargs='?',default=ROOT/'dry_take4.npz')
    parser.add_argument('--camera',default=sp.HERE/'inputs/cabinet.csv')
    args=parser.parse_args()
    prepare(args.dry,sp.Camera(args.camera))
