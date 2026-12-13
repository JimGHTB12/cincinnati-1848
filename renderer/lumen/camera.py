"""Metric shot list, in the shared east/up/south axes. Each tuple specifies
end times, camera track, pan targets, 36 mm sensor focal length and f-number."""
import numpy as np, csv, math, sys
from pathlib import Path
root=Path(__file__).resolve().parents[2]/'director'
shots=[
(3.25,(290.39,20.09,510.15),(290.983,20.008,510.366),(291.116,20.017,510.607),(291.0864,20,510.5732),73,6.7,"brass"),
(8, (289.7,20.32,509.3),(289,20.37,509.3),(-18,17,-27),(16,16,-29),88,7.1,'rooftop'),
(17,(27,1.7,61),(9,2.1,52),(-13,9,11),(-21,9,11),27,4,'embassy'),
(23,(-6,1.04,31),(-13,1.21,30),(-28,3.6,18),(-30,4.28,18),34,3.5,'wheel'),
(31,(-48,8.4,31),(-36,9.2,27),(8,10.5,6),(14,15.15,-14),35,4.8,'pilothouse'),
(39,(4,13,-29),(10,12.2,-32),(27,17,-77),(38,17,-77),46,5.6,'row'),
(46,(-25,15.99,-121),(-28,15.95,-120),(-41.5,15.23,-108),(-36.1,15.2,-108),38,4.6,'broadway'),
(52,(79,30.85,-38),(75,31.55,-39),(-202.7,52.65,-570),(-193,52.33,-570),404,5.6,'clock'),
(60,(174,24,242),(138,23,245),(125,14,-22),(-21,12,-22),38,7.1,'ohio')]
def sample(t):
    k=next(i for i,row in enumerate(shots) if t<row[0])
    end,a,b,c,d,f,stop,title=shots[k]
    start=shots[k-1][0] if k else 0
    u=(t-start)/(end-start)
    u=.6*u+.4*(3-2*u)*u*u
    pos=np.array(a)*(1-u)+np.array(b)*u
    aim=np.array(c)*(1-u)+np.array(d)*u
    if 2<=k<=4:
        pos[0]+=60
        aim[0]+=60
    # Roll, pitch and heave of a small vessel carrying the camera
    amp=[.0001,.012,.88,1,.34,.038,.061,.008,.11][k]
    roll=amp*(.006*math.sin(1.56*t)+.003*math.sin(2.3*t-.4))
    pos+=amp*np.array([.05*math.sin(1.2*t),.052*math.sin(2.37*t)+.03*math.sin(3.6*t),.058*math.sin(1.53*t+.3)])
    dist=np.linalg.norm(aim-pos)
    if k==0:
        # The image reflected in the convex surface lies behind the glass.
        # R_axial = r^2 / sag. With the riverfront effectively at infinity
        # the paraxial virtual image plane is at R_axial/2.
        s=np.clip((u-.33)/.51,0,1)
        dist=np.linalg.norm(pos-[291.0864,20,510.5732])-.068+(.068+.042**2/.016)*s*s*(3-2*s)
    aim+=amp*dist*np.array([.0021*math.sin(t),.0027*math.sin(1.4*t),0])
    return [t,*pos,*aim,np.degrees(2*np.arctan(18/f)),dist,f*.001/(2*stop),roll,k+1]
def write(name="camera"):
    rows=np.array([sample(k/24) for k in range(1440)])
    np.savetxt(root/(name+'.csv'),rows,delimiter=',',fmt='%.9f',comments='',header='time_s,eye_x,eye_y,eye_z,aim_x,aim_y,aim_z,hfov_deg,focus_m,aperture_radius_m,roll_rad,shot')
    rows.astype('f').tofile(root/(name+'.bin'))
if __name__=='__main__':write(*sys.argv[1:])
