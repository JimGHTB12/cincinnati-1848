"""Light air out of the north, v6. Pinned triangular signal pennants. Stateless seconds."""
import json
from pathlib import Path
import numpy as np
def _prepare():
    bs=json.loads(Path(__file__).with_name('berths.json').read_text())
    selected=[b for b in bs if b['kind']=='packet' and b['style'] in [0,2,5,8,11,15,19,24,28]]
    marks=[];colors=[]
    for b in selected:
        l=.47555555556*b['L'];a=b['yaw']
        marks.append(b.get('loaded_spar',[b['x']+l*np.cos(a),13.48*b['H']/20.05,b['z']+l*np.sin(a)]))
        colors.append([(126,39,30),(47,58,67),(164,116,63),(151,46,31)][b['style']%4])
    s,t=np.mgrid[0:1:43j,-.5:.5:11j]
    k=np.arange(s.size).reshape(s.shape)[:-1,:-1]
    f=(k[...,None]+[0,11,1,1,11,12]).reshape(-1,3)
    faces=(np.arange(len(marks))[:,None,None]*s.size+f).reshape(-1,3).astype('i')
    c=np.broadcast_to(np.array(colors,dtype='B')[:,None,:],(len(marks),len(f),3)).copy()
    c[:,(s.ravel()[f[:,0]]<.06)|(s.ravel()[f[:,0]]>.8)]=[206,195,163]
    return np.array(marks)[:,None,None,:],s[None],t[None],dict(faces=faces,kinds=np.full(len(faces),10,'B'),colors=c.reshape(-1,3))
_origin,_s,_v,_static=_prepare()
def frame(t:float):
    s,v=_s,_v
    i=np.arange(len(_origin))[:,None,None]
    a=t*1.93-8.13*s+1.49*i
    # Integrate unit tangents along the tail so gusts unroll the cloth without length pumping.
    lean=.735+.088*np.sin(.81*t+1.17*i)+.127*np.sin(a)+.15*np.exp(-7*s)
    yaw=.054+.14*np.sin(a*.72)+s*.195*np.sin(2.66*a+v*1.1)
    tangents=np.stack([-np.cos(lean)*np.sin(yaw),-np.sin(lean),np.cos(lean)*np.cos(yaw)],3)
    pts=np.cumsum(tangents*(1.87+.15*np.sin(i))[...,None]/42,axis=1)
    pts-=pts[:,0:1].copy()
    pts[...,1]+=v*.562*(1-.983*s)
    pts[...,0]+=.041*np.sin(a*2+4*v)*s
    return dict(**_static,vertices=(pts+_origin).reshape(-1,3).astype('f'))

_pennants=frame
_path=Path(__file__).with_name('skiffs.npz')
_boat=None
if _path.exists():
    with np.load(_path,allow_pickle=False) as d:
        _boat={k:d[k] for k in ('pose','centre','vertices','faces','colors','kinds','offsets','anchors','ids')}
        if 'normals' in d:_boat['normals']=d['normals']
    _nt=46
    _nf=9
    _theta=np.arange(_nf)*(2*np.pi/_nf)
    _tt=np.linspace(0.,1.,_nt)[None,:,None]
    _nodes=np.arange(_nt*_nf).reshape(_nt,_nf)
    _a=_nodes[:-1];_c=np.roll(_a,-1,axis=1)
    _rope_tris=np.stack((_a,_c,_c+_nf,_a,_c+_nf,_a+_nf),axis=-1).reshape(-1,3)
    _rope_tris=(_rope_tris[None]+np.arange(5)[:,None,None]*_nt*_nf).reshape(-1,3)
    _nv_flag=len(_origin)*_s.size
    _joined={}
    _joined['faces']=np.concatenate([_static['faces'],_boat['faces']+_nv_flag,_rope_tris+_nv_flag+len(_boat['vertices'])]).astype('i')
    _joined['colors']=np.concatenate([_static['colors'],_boat['colors'],np.broadcast_to(np.array([132,105,75],'B'),(len(_rope_tris),3))])
    _joined['kinds']=np.concatenate([_static['kinds'],_boat['kinds'],np.full(len(_rope_tris),15,'B')])
    _start,_shore=np.moveaxis(_boat['anchors'],1,0)
    _span=np.linalg.norm(_start-_shore,axis=1)
    _sag=np.minimum(.382,.064*_span+.031)
    _up=np.array([0.,1.,0.])
    _length=np.linalg.norm(np.diff(_start[:,None,:]*(1-_tt)+_shore[:,None,:]*_tt-
                                    4*_tt*(1-_tt)*_sag[:,None,None]*_up,axis=1),axis=2).sum(1)
def _unit(X):return X/np.maximum(1e-10,np.linalg.norm(X,axis=-1,keepdims=True))
def _poses(t):
    u=np.clip(float(t)*60,0.,3600.);i=min(3599,int(u))
    a,b=_boat['pose'][i:i+2]
    q=a+(b-a)*(u-i)
    pitch,roll,yaw=q[:,3:].T
    xo=np.stack((np.cos(yaw)*np.cos(pitch),np.sin(pitch),np.sin(yaw)*np.cos(pitch)),1)
    z=np.stack((-np.sin(yaw),np.zeros_like(yaw),np.cos(yaw)),1)
    zo=z*np.cos(roll)[:,None]+np.cross(z,xo)*np.sin(roll)[:,None]
    M=np.stack((xo,np.cross(zo,xo),zo),axis=2)
    origin=_boat['centre']
    p=origin+q[:,:3]-np.einsum('ijk,ik->ij',M,origin)
    return np.concatenate([M,p[:,:,None]],axis=2)
def _painter(t,T):
    # Recompute sag from each span. Contact point on the packet remains stationary.
    bow=np.einsum('ijk,ik->ij',T[:,:,:3],_start)+T[:,:,3]
    p=(1-_tt)*bow[:,None,:]+_tt*_shore[:,None,:]
    sag=_sag.copy()
    arc=4*_tt*(1-_tt)*_up
    for j in range(4):
        diff=np.diff(p-sag[:,None,None]*arc,axis=1)
        length=np.linalg.norm(diff,axis=2).sum(1)
        deriv=(_unit(diff)*(-np.diff(arc,axis=1))).sum((1,2))
        sag=np.clip(sag+(_length-length)/np.maximum(.0001,deriv),.026,.54)
    center=p-sag[:,None,None]*arc
    axis=_unit(np.gradient(center,axis=1));u=_unit(np.cross(_up,axis));v=np.cross(axis,u)
    ring=u[:,:,None,:]*np.cos(_theta)[:,None]+v[:,:,None,:]*np.sin(_theta)[:,None]
    return (center[:,:,None,:]+.01017*ring).reshape(-1,3)
def frame(t:float):
    """Flags and, when published, the five moored skiffs and two-ended painters."""
    if not np.isfinite(t):raise ValueError('Time must be finite')
    flags=_pennants(t)
    if _boat is None:return flags
    T=_poses(t)
    xyz=np.empty_like(_boat['vertices'])
    offsets=_boat['offsets']
    normals=None
    if 'normals' in _boat:
        normals=np.zeros((_nv_flag+len(xyz)+len(T)*_nt*_nf,3),'f')
    for (a,b),matrix in zip(zip(offsets,offsets[1:]),T):
        xyz[a:b]=_boat['vertices'][a:b]@matrix[:,:3].T+matrix[:,3]
        if normals is not None:
            normals[_nv_flag+a:_nv_flag+b]=_boat['normals'][a:b]@matrix[:,:3].T
    result=dict(**_joined,vertices=np.concatenate([flags['vertices'],xyz,_painter(t,T)]).astype('f'))
    if normals is not None:result['normals']=normals
    return result
