"""CPU replay at both ends of every shutter and all wet-contact transitions."""
from pathlib import Path
import importlib.util
import numpy as np
from contacts40 import sample,schedule
D=Path(__file__).resolve().parents[2]/'modules'
def load(folder):
    spec=importlib.util.spec_from_file_location(folder,D/folder/'dynamic.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m
def run():
    clock=schedule(D/'splash_caustics/events.inl')
    mod=load('terrain_levee')
    with np.load(D/'terrain_levee/data/rut_response.npz') as npz:pool=len(npz['faces'])
    active=0;removed=0;touched=set()
    report={}
    probe=sample(mod,'terrain_levee',42.04,1009,pool,clock,report)
    assert report['tread_sweeping'] and not report['road_sheet_events']
    assert not np.any(probe['kinds'][pool:]==32)
    assert report['retired_road_bead_faces']>0,report
    for k in range(958,1109):
        for f in [-.0104,.0104]:
            t=k/24+f;report={}
            org=mod.frame(t);chk=sample(mod,'terrain_levee',t,k,pool,clock,report)
            assert np.array_equal(org['vertices'],chk['vertices'])
            assert np.array_equal(org['normals'],chk['normals'])
            for s in ('faces','colors','kinds'):
                assert np.array_equal(org[s][:pool],chk[s][:pool])
                assert np.array_equal(org[s][org['kinds']==31],chk[s][chk['kinds']==31])
            if report:
                active+=1;count=report['retired_road_bead_faces']
                assert not np.any(chk['kinds'][pool:]==32)
                assert count==len(org['faces'])-len(chk['faces'])
                removed+=count
                if count:touched.add(k)
            else:assert np.array_equal(org['faces'],chk['faces'])
    print(len(clock),'impacts',pool,'pool faces',active,'sheet strata',removed,'retired faces',len(touched),'source frames, footprint & water exact')
    mod=load('river_sim')
    for k in range(1317,1345):
        t=k/24
        report={};chk=sample(mod,'river_sim',t,k,pool,clock,report)
        assert bool(report)==(1327<=k<=1334)
        expected=mod.frame(t,hoof_spray=not report)
        for key in chk:assert np.array_equal(chk[key],expected[key])
    print('River debris and all nonoverlapping spray exact')
if __name__=='__main__':run()
