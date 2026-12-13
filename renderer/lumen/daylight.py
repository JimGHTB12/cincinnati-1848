"""Linear Rec.709 to naked-eye daylight on a finite-luminance SDR display.
White from the rendered sky integral and direct normal beam. A single
cone-adaptation transform is shared across the view. No spatial filters.
"""
import numpy as np
Y=np.array([.2126729,.7151522,.072175],np.float32)
M=np.array([[.8951,.2664,-.1614],[-.7502,1.7135,.0367],[.0389,-.0685,1.0296]])@np.array([[.4124564,.3575761,.1804375],[.2126729,.7151522,.072175],[.0193339,.119192,.9503041]])
def scale(white):
    # Bradford transform with display D65 white as target.
    w=np.asarray(white,float)
    return (np.linalg.inv(M)@np.diag((M@np.ones(3))/(M@w))@M).astype(np.float32)
def visible(a,white):
    return np.maximum(a@scale(white).T,0)
def luminous_y(a):
    return a@Y
def adapt(y,row_step=12):
    # The visual field integrates a roughly log response. A small contribution
    # from the surrounding open sky remains even at close fixation.
    h,w=y.shape
    band=y[::row_step,::12]
    return np.exp(np.log(band+.006).mean(dtype=np.float64))-.006
def transfer(visible_rgb,stop=0,scene_mean=None):
    l=luminous_y(visible_rgb)
    env=adapt(l) if scene_mean is None else scene_mean
    gain=np.float32((.125/(.015+env))**.215*1.26*2.**stop)
    # Preserve radiance ratios until the display runs out of room.
    # The continuous white shoulder is achromatic and invertible.
    L=l*gain
    g=gain*(1+L**1.61)**(-1/1.61)
    rgb=visible_rgb*g[...,None];Y=(l*g)[...,None]
    ratio=np.minimum(1,np.maximum(0,1-Y)/np.maximum(rgb.max(-1,keepdims=True)-Y,.000001))
    return np.clip(Y+(rgb-Y)*ratio,0,1)
def encode(rgb,depth):
    o=np.where(rgb<.0031308,rgb*12.92,1.055*rgb**(1/2.4)-.055)
    return np.rint(o*((1<<depth)-1)).astype(np.uint8 if depth==8 else np.uint16)
def output(a,frame,depth=8,stop=0,white=(1.1005,1.00597,.91916),mean=None):
    import os
    workers=int(os.getenv('CINE_DISPLAY_THREADS','1'))
    # Retain global adaptation. Only tile when the same mean is provided to every tile.
    if workers<=1 or mean is None or a.ndim!=3 or a.shape[0]*a.shape[1]<1000000:
        return encode(transfer(visible(a,white),stop,mean),depth)
    from concurrent.futures import ThreadPoolExecutor
    out=np.empty(a.shape,np.uint8 if depth==8 else np.uint16)
    def tile(y):
        out[y:y+96]=encode(transfer(visible(a[y:y+96],white),stop,mean),depth)
    with ThreadPoolExecutor(max_workers=min(workers,32)) as pool:
        list(pool.map(tile,range(0,len(a),96)))
    return out
