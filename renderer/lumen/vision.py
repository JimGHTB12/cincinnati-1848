"""Accommodation and a photopic schematic eye.

For each candidate fixation, trace rays backwards from the fovea through
vitreous, posterior and anterior crystalline lens, aqueous and both corneal
surfaces. Lengths in this solver are mm. Each rendered direction is resolved
as if inspected foveally so that the display viewer can choose where to look.
Surface powers and asphericities follow Navarro, Santamaria & Bescos,
JOSA A 2(8), 1273–1281, 1985, tables 1, 2, 4, 5, doi:10.1364/JOSAA.2.001273.
"""
import numpy as np
from scipy.optimize import brentq
from functools import lru_cache
# Cauchy interpolation of Fraunhofer F/C data. Subtract the daylight-zero
# term to preserve the base emmetropic prescription convention.
BASE=np.array([1.336,1.42,1.3374,1.376,1.])
F=np.array([1.3407,1.42625,1.3422,1.3807,1.])
C=np.array([1.3341,1.4175,1.3354,1.37405,1.])
DISP=(F-C)/((1000/486.1)**2-(1000/656.3)**2)
def path(u,A,length,nm):
    """Intersect exact surfaces of revolution. u is initial tangent, mm/mm."""
    m=np.log1p(A)
    anterior=10.2-1.75*m
    posterior=-6+.2294*m
    ac=3.05-.05*m
    thickness=4+.10*m
    c=(1/-posterior,-1/anterior,-1/6.5,-1/7.72)
    q=(-1-.125*m,-3.1316-.34*m,0.,-.26)
    aperture=-ac-.55
    pos=(aperture-thickness,aperture,-.55,0.)
    I=BASE[:,None]+DISP[:,None]*((1000/np.asarray(nm))**2-(1000/555)**2)
    I[1]+=.00009*(10*A+A*A)
    r=0.;z=-length
    for i in range(4):
        r=r+u*(pos[i]-z)
        k=c[i];g=1+q[i]
        b=1-k*r*u
        sag=k*r*r/(b+np.sqrt(b*b-(k*r)**2*(u*u+g)))
        r=r+sag*u;z=pos[i]+sag
        nx=-r*k;nz=1-g*k*sag
        norm=1/np.sqrt(nx*nx+nz*nz)
        nx*=norm;nz*=norm
        eta=I[i]/I[i+1]
        uz=1/np.sqrt(1+u*u)
        ci=uz*(nx*u+nz)
        delta=np.sqrt(1-eta*eta*(1-ci*ci))-eta*ci
        u=(eta*uz*u+delta*nx)/(eta*uz+delta*nz)
    return r-(3.05+z)*u,u
def bundle(radius,A,length,nm):
    # Sample apparent pupil area uniformly, solve for retinal ray angles.
    u=radius/22.
    for _ in range(3):
        h,a=path(u,A,length,nm)
        u=u*radius/h
    return path(u,A,length,nm)
def error(length,A,power,pupil=1.29):
    h,u=bundle(np.sqrt((.5+np.arange(15))/15.)*pupil,A,length,555.)
    return np.sum(h*(u+h*power*.001))/np.sum(h*h)
L=brentq(lambda d:error(d,0,0),22.,26.)
@lru_cache(maxsize=256)
def table(dioptres,radius):
    # Solve the anterior lens power needed for the axial distance. Stop at
    # the nearest attainable point rather than forcing unlimited accommodation.
    f=lambda a:error(L,a,dioptres,radius)
    A=brentq(f,0,8.) if f(0)*f(8.)<0 else (8. if f(8.)>0 else 0.)
    r=(np.arange(128)+.5)/128*radius
    rows=np.empty((128,4),'f')
    rows[:,0]=r*.001
    for i,wave in enumerate((609.006375,534.939772,461.132024)):
        h,u=bundle(r,A,L,wave)
        assert abs(h-r).max()<.0001
        rows[:,i+1]=u
    return rows,A
def render_table(focus,pupil_m):
    return table(round(1/max(.12,float(focus)),4),round(pupil_m*1000,3))[0]
if __name__=='__main__':
    print('Emmetropic length',L)
    for d in (1e5,700,50,20,1,.7,.5,.3,.25,.2):
        t,a=table(1/d,1.29)
        angles=t[:,1:]+t[:,0:1]/d
        print('%6.1fm  %5.3fD RMS arcmin'% (d,a),np.sqrt(np.mean(angles**2,axis=0))*3437.75,'central RMS (mm)',np.sqrt(np.mean(angles[:,1]**2))*d*1000)
