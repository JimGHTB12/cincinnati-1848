"""September low water. Public interface takes scalars or broadcastable NumPy arrays in world metres."""
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import map_coordinates,gaussian_filter

ROOT=Path(__file__).resolve().parent
# Station offsets from the city grid. The course is straightened for the v1 moorings.
X=[-5000,-4000,-3000,-2200,-1400,-950,-650,-420,0,290,410,560,720,930,1200,1550,1900,2250,2650,3000,3500,3900,4350,4800,5200]
N=[-480,-310,-160,-62,-8,26,11,0,0,0,0,-49,-118,-225,-435,-759,-1120,-1420,-1700,-1880,-2020,-2010,-1900,-1600,-1300]
S=[-20,182,315,420,487,501,481,455,450,432,410,369,310,201,35,-192,-540,-895,-1250,-1460,-1580,-1540,-1270,-944,-625]
_n=PchipInterpolator(X,N)
_s=PchipInterpolator(X,S)
def ramp(x,a,b):
    t=np.clip((x-a)/(b-a),0,1)
    return t*t*(3-2*t)
def blend(a,b,f):return a+(b-a)*f
def north_z(x):
    x=np.asarray(x,dtype=float)
    return _n(x)+ramp(np.abs(x),425,860)*(2*np.sin(x*.053)+.41*np.sin(x*.183)+.17*np.sin(.412*x))
def south_z(x):
    x=np.asarray(x,dtype=float)
    return _s(x)+ramp(abs(x-425),165,260)*(3.4*np.sin(.05*x)+1.21*np.sin(.127*x)+.38*np.sin(x*.32))
def datum(d):return np.clip(d,0,76)*.15+np.clip(d-76,0,64)*.065+np.maximum(d-140,0)*.03
def lawrence(d):return 305+2.5*np.sin(.079*d)+.68*np.sin(.215*d)-.043*(76-d)
def historic_creek_axis(z):
    d=-118-z
    return 720-.29*np.maximum(0,d-76)-.18*np.maximum(0,d-320)+.20*np.maximum(0,d-900)
# Contemporary design. Main water level to the low Ohio datum, 13 + 9 x 11 ft.
FOOT=.3048
HEAD_STATIONS=-300.-80*np.arange(10)
LOCK_WIDTH=18*FOOT
LOCK_RISE=np.array([13]+[11]*9)*FOOT
LEVELS=np.r_[0.,LOCK_RISE.cumsum()]
AXIS_SLOPE=.42875
def canal_x(z):
    """Straight flight above the Front Street crossing, then a skewed tailrace."""
    z=np.asarray(z,float)
    return 720+.29*np.minimum(0,z+194)+(AXIS_SLOPE-.29)*np.minimum(0,z+269)
def lock_y(z):
    z=np.asarray(z,float)
    n=np.clip(np.floor((-z-300.)/80).astype(int)+1,0,10)
    return LEVELS[n]
def canal_frame(x,z):
    """Plan-normal offset and projected longitudinal station on the lock flight."""
    side=x-canal_x(z)
    spacing=np.sqrt(1+AXIS_SLOPE**2)
    straight=z< -269
    return np.where(straight,side/spacing,side),np.where(straight,z+side*AXIS_SLOPE/spacing**2,z)
def road_z(x):
    return -465-.42*(x-740)-18*np.sin(x*.022)
def road_weight(x,z):
    return ramp(x,755,819)*(1-ramp(x,1090,1175))*(1-ramp(abs(z-road_z(x)),2.34,7))
def vineyard(x,z):
    # Longworth property, east shoulder. Exclude lanes and summit.
    a=(x-1160)/187
    b=(z+871+1.01*(x-1160))/117
    return ramp(1-a*a-b*b,0,.28)*ramp(north_z(x)-z,185,225)
def terrace_d(x,z):
    return -z-1.01*(x-1160)-871+6*np.sin(.018*x)+1.3*np.sin(.043*x+.006*z)
def terrace_offset(q):
    # inward bank at each course, shallow planting shelf and a sharp riser
    t=(q+2.6)%5.2-2.6
    return -.205*t*(1-ramp(abs(t),1.96,2.6))
def _outer(x,z):
    global _dem
    if _dem is None:_dem=gaussian_filter(np.load(ROOT/'data/3dep.npy'),2.3)
    x,z=np.broadcast_arrays(x,z)
    y=map_coordinates(_dem,[(z.ravel()+5200)/5,(x.ravel()+7100)/5],order=1,mode='nearest')
    return y.reshape(x.shape)-135.5
_dem=None
def land_y(x,z):
    """Bare earth including rut-scale drainage at Lawrence. Excludes stone crowns and plants."""
    x,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(z,float))
    d=north_z(x)-z
    k=z-south_z(x)
    # Drought gravel shelf on the Kentucky bank, high-water terrace above.
    ky=.052*np.clip(k,-44,16)+.156*np.clip(k-16,0,62)+.014*np.maximum(k-78,0)
    ky+=ramp(abs(x-290),25,82)*ramp(abs(x-560),20,52)*ramp(k,0,31)*(.54*np.sin(.087*x+.04*z)+.12*np.cos(z*.31+x*.28))
    bed=np.maximum(-6.25+.53*np.sin(.032*x+.021*z),np.maximum(.345*d,.052*k))
    y=datum(np.minimum(d,680))
    if np.any((d>600)|(x>410)|(x<-420)|(k>155)):
        # Remove later highways, channelization and fill near the city. Elevation
        # control comes from the broader 3DEP ridge, displaced to the period bank.
        ext=ramp(np.maximum.reduce([d-600,x-410,-420-x]),0,340)
        warp=ramp(x,150,750)*(1-ramp(x,1600,3200))*ramp(z,-2100,-1200)
        mountain=_outer(x+warp*56,z-warp*242)
        ky=blend(ky,_outer(x,z-155*ramp(x,-1000,0)),ramp(k,155,450))
        summit=np.hypot((x-855)*.83,z+905)
        mountain=blend(mountain,130-0.00045*np.maximum(summit-26,0)**2,1-ramp(summit,28,192))
        # Dendritic tributary valley, with its local divide preserved north of the cut.
        valley=abs(x-historic_creek_axis(z))
        valley_y=16+.019*np.maximum(0,-z-295)
        mountain=blend(mountain,np.minimum(mountain,valley_y), (1-ramp(valley,40,207))*ramp(x,200,390)*(1-ramp(-z,1450,2280)))
        y=blend(y,np.maximum(14+.006*d,mountain),ext*ramp(d,140,354))
        y+=vineyard(x,z)*terrace_offset(terrace_d(x,z))
        road=road_weight(x,z)
        if np.any(road>0):
            use=road>0
            y=np.asarray(y).copy()
            yr=_outer(x[use]+56,road_z(x[use])-242)
            y[use]=blend(y[use],np.maximum(16.1,yr),road[use])
        # Canal: banks, lock chambers and a level outfall joining the Ohio.
        creek=abs(x-canal_x(z)+15+3*np.sin(np.maximum(0,-z-275)*.031))
        y=blend(y,np.maximum(-.8,(-z-239)*.022), (1-ramp(creek,4.6,8.2))*ramp(-z,106,123)*(1-ramp(-z,690,1030)))
        # The two waterways meet the bridge through separate open cuts.
        y=blend(y,np.minimum(y,2.18+.017*np.maximum(0,-z-135)),
                ramp(x-canal_x(z),-15,-11)*(1-ramp(x-canal_x(z),-5,0))*ramp(-z,111,127)*(1-ramp(-z,231,246)))
        side,station=canal_frame(x,z)
        q=lock_y(station);dist=abs(side)
        toe=q+1.32+np.maximum(0,dist-8.6)*.76
        path=(1-ramp(dist,13.2,31.2))*ramp(-z,123,148)*(1-ramp(-z,1050,1107))
        path*=ramp(side,-12.3,-8.03)
        y=blend(y,toe,path)
        # Lower the fill in the mouth with a graded earth slope. Both cuts
        # meet rusticated wing walls rather than nearly vertical bare soil.
        skirt=np.maximum(0,np.maximum(side-8,-side-21.5))
        bank=1.13+.73*skirt+.09*np.maximum(0,-z-199)
        mouth=(1-ramp(skirt,11,24))*ramp(-z,115,139)*(1-ramp(-z,256,307))
        y=blend(y,np.minimum(y,bank),mouth)
        # Moderate the west bank of the millrace as it climbs the deep cut.
        creek_floor=np.maximum(-.8,(-z-239)*.022)
        floodbank=creek_floor+1.47+np.maximum(0,creek-5.4)*.94
        shape=(1-ramp(creek,10,23))*ramp(-z,129,169)*(1-ramp(-z,724,1020))
        shape*=1-ramp(side,-11.1,-8.24)
        y=blend(y,np.minimum(y,floodbank),shape)
        # Graded abutments to Front Street. The two barrels of the bridge
        # remain open on both sides all the way down to the water.
        approach=1-ramp(abs(z+252),7.84,28.4)
        raised=np.minimum(ramp(side,6.21,8.65)+1-ramp(side,-24,-21.2),1)
        blend_in=raised*(1-ramp(skirt,5,19))*approach
        y=blend(y,np.maximum(15.47,y),blend_in)
        wall=1-ramp(dist,6.03,7.92)
        y=blend(y,q-1.52,wall*ramp(-z,108,121)*(1-ramp(-z,1049,1093)))
    y-=ramp(d,0,4)*(1-ramp(d,71,96))*(.27*np.exp(-((x-lawrence(d))/1.05)**2)+.04*np.exp(-((x-lawrence(d))/3.9)**2))
    return np.where(k>=0,ky,np.where(d>=0,y,bed))
if __name__=='__main__':
    x=np.arange(-5000,5200.01,.25)
    np.savetxt(ROOT/'shoreline.csv',np.column_stack((x,north_z(x),south_z(x))),fmt='%.5f',delimiter=',',header='x,north_z,south_z',comments='')
    for x,z in [(0,-76),(290,510),(560,369),(855,-905),(720,-170),(1290,-925),(-202,-570)]:print(x,z,land_y(x,z))
