"""Choose one source for the lofted liquid at each physical contact.

The 120 Hz road and Ohio wave solvers keep running. Only the bead topology
at a valid wet-impact sheet is replaced. Every deposited footprint stays.
"""
from pathlib import Path
import numpy as np

def schedule(path):
    events=[]
    for row in Path(path).read_text().splitlines():
        if not row.lstrip().startswith('{'):continue
        a=row.split('{')[1].split('}')[0].split(',')
        if len(a)!=8:raise ValueError(row)
        time=float(a[0]);kind=int(a[7])
        if kind in (1,2):events.append(time)
    if not events:raise ValueError('empty wet road contacts')
    return np.asarray(events,dtype=np.float64)
def road(t,model,count,events,report):
    age=t-events
    active=int(np.count_nonzero((age>0)&(age<=np.float32(.33))))
    # The rolling wet tread begins displacing the pool 1/30 s before its
    # first discrete bead source. The contact sheet spans both axles.
    sweeping=42.00833333<=t<=45.82
    if not (active or sweeping):return model
    keep=np.asarray(model['kinds'])!=32
    assert len(keep)>=count and not keep[:count].any()
    keep[:count]=True
    report.update(road_sheet_events=active,tread_sweeping=sweeping,
                  retired_road_bead_faces=int((~keep).sum()))
    if keep.all():return model
    model=dict(model)
    for key in ('faces','colors','kinds'):model[key]=model[key][keep]
    if len(model['normals'].shape)==3:model['normals']=model['normals'][keep]
    return model
def sample(mod,name,t,frame,pool,events,report):
    if name=='river_sim' and 1327<=frame<=1334:
        report['replaced_hoof_spray']=True
        return mod.frame(t,hoof_spray=False)
    mesh=mod.frame(t)
    if name=='terrain_levee':return road(t,mesh,pool,events,report)
    return mesh
