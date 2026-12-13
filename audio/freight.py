"""Additional finite screens for #13. Receivers and source rays in east, up, south."""
from pathlib import Path
from functools import lru_cache
import json
import numpy as np
import space as sp
import coach


@lru_cache(maxsize=1)
def cargo():
    records=json.loads((Path(__file__).with_suffix('.json')).read_text())
    return sp.Screens(np.array([record['bounds'] for record in records]),sp.lib)


@lru_cache(maxsize=1)
def wagon():
    # Sparse undercarriage stays open. Body extents relative to spring seat
    # are an acoustic proxy inside the measured 1.836 x 1.6 m wheel rectangle.
    return sp.Screens([[-.87,-.22,-.64,.87,.49,.64]],sp.lib)


def additional(source,receiver,arrival):
    """Excess around the most obstructing new screen, in metres."""
    excess=cargo().detour(source,receiver)
    # Outside the carriage pass there can be no close wagon shadow at this mic.
    active=(arrival>=35)&(arrival<51)&(receiver[:,2]<-80)&(receiver[:,2]>-140)
    if not active.any():return excess
    src,dst=source[active],receiver[active]
    t=arrival[active]
    # Approximate the time the ray crosses the moving body, then transform
    # the endpoints to that frame. Doors and spokes are not sealed walls.
    center=coach.spring_location(t)
    vector=src-dst
    u=np.clip(((center-dst)*vector).sum(1)/np.maximum(.01,(vector*vector).sum(1)),0.,1.)
    at=t-u*sp.length(vector)/sp.C
    center=coach.spring_location(at)
    suspension=coach.ride()
    pitch=np.interp(at,suspension[:,0],suspension[:,7])
    bank=np.interp(at,suspension[:,0],suspension[:,8])
    def local(q):
        x,y,z=(q-center).T
        x,y=x*np.cos(pitch)+y*np.sin(pitch),y*np.cos(pitch)-x*np.sin(pitch)
        return np.c_[x,y*np.cos(bank)+z*np.sin(bank),z*np.cos(bank)-y*np.sin(bank)]
    excess[active]=np.maximum(excess[active],wagon().detour(local(src),local(dst)))
    return excess
