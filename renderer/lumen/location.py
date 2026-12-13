"""Inspect positions and lines of sight on the packet decks and river banks."""
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def load(name):
    return np.loadtxt(root/(name+'.csv'),skiprows=1,delimiter=',')
def write(name,table):
    np.savetxt(root/(name+'.csv'),table,delimiter=',',fmt='%.9f',comments='',header=(root/'camera.csv').open().readline().strip())
def locate(t,start,p,q,hfov=60,n=1):
    for k in range(max(start-n,0),min(start+n+1,len(t))):
        t[k,1:4]=p;t[k,4:7]=q;t[k,7]=hfov;t[k,8]=np.linalg.norm(np.subtract(q,p));t[k,9]=.00129;t[k,10]=0.
def scout():
    a=load('roof')
    for name,offset in [('forward',0),('side',4)]:
        t=load(name)
        for k in [552,648,738]:
            row=t[k];locate(a,k+offset,row[1:4],row[4:7],row[7])
    for k,p,q in [(570,(41.33,12.355,11.16),(46.74,12.24,12.10)),(574,(42.6,12.35,11.40),(46.74,12.20,12.26)),(578,(43.84,12.35,11.87),(46.74,12.19,12.33))]:locate(a,k,p,q,65)
    # Look aft toward the wheelhouse, or starboard to the smoke of industry.
    for k,p,q in [(602,(56.05,9.593,12.23),(46.6,11.71,12.13)),(610,(52.38,9.593,11.95),(46.6,11.98,12.1)),(620,(44.1,9.24,16.88),(62,8.88,13.45))]:locate(a,k,p,q,74)
    for i,az in enumerate([-20,6,26,43,51]):
        r=np.radians(az);point=np.array([289.7,20.32,509.3])
        locate(a,1260+i*10,point,point+620*np.array([np.sin(r),.007,-np.cos(r)]),58 if i!=4 else 43)
    write('locations',a)
if __name__=='__main__':scout()
