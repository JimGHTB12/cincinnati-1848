"""Direct acoustic flight time and editorial sample markers in each distinct take."""
import csv
import numpy as np
from scipy.optimize import brentq
from space import Camera, HERE, SR
from weather import flight
import coach
import skiff
import pedestrians
import soles
import messenger
import steam
import contact_sound as motion

def arrivals(cam,emit,p):
    """Wavefront crossing(s). A cut can omit the onset, or hear the same onset twice."""
    p=np.asarray(p,float)
    times=[]
    for i,(a,b,curve) in cam.takes.items():
        if emit>b or emit+8<a:continue
        def error(t):
            e=curve(np.clip(t,*curve.x[[0,-1]]))[:3]
            delta=e-p
            d=np.linalg.norm(delta)
            return t-emit-flight(p,e,d)
        if error(a)<=0 and error(b)>0:
            t=brentq(error,a,b,xtol=1e-10)
            times.append((i,t))
    return times

def write(cam,manifest,root=HERE):
    def output(i,t):
        return t+cam.shifts[cam.takes[i][0]]
    def rows():
        for ev in manifest['events']:
            if 'direct' not in ev['paths']:continue
            events=arrivals(cam,ev['emission_s'],ev['xyz_start'])
            ev['source_arrivals_s']=[round(t,6) for i,t in events]
            ev['direct_arrivals_s']=sorted(round(output(i,t),6) for i,t in events)
            for i,t in events:
                yield [t,ev['emission_s'],i,ev['stem'],ev['source'],*ev['xyz_start']]
        marks=[(motion.engagement(),'estimated tooth flank engagement')]
        for thumb,digit in [(False,'index'),(True,'thumb')]:
            onset,release=motion.finger_intervals(thumb)
            marks.append((release,digit+' loses rim support'))
        for a,label in marks:
            p=motion.carriage_position(np.array([a]))[0] if 'tooth' in label else motion.finger_position(np.array([a]),'thumb' in label)[0]
            for i,t in arrivals(cam,a,p):
                yield [t,a,i,'pinion',label,*p]
        for a,p,label in pedestrians.loading_times():
            for i,t in arrivals(cam,a,p):
                yield [t,a,i,'footsteps',label,*p]
        for a,p,label in pedestrians.cues():
            for i,t in arrivals(cam,a,p):
                yield [t,a,i,'footsteps',label,*p]
        # Human contacts are direct source events. One continuous pressure
        # source per gig hoof needs an additional marker at each stance.
        for actor,leg,a,b,x,y,z in soles.supplemental():
            if actor!=41:continue
            p=soles.gig_path(int(leg))(np.array([a]))[0]
            for i,t in arrivals(cam,a,p):
                yield [t,a,i,'footsteps','gig hoof contact '+str(int(leg)),*p]
        for a,node,p,v,ds in messenger.entries():
            for i,t in arrivals(cam,a,p):
                yield [t,a,i,'timber','messenger wetting node '+str(node),*p]
        for side in (-1,1):
            for dt in steam.releases(23,side):
                a=4+dt
                p=[-612+a*1.55,19,101+side*2.55]
                for i,t in arrivals(cam,a,p):
                    yield [t,a,i,'steam','stack blowdown '+str(side),*p]
        for a,p,label in skiff.cues():
            for i,t in arrivals(cam,a,p):
                yield [t,a,i,'yawl',label,*p]
        for index in range(8,12):
            times,loads,_,_=coach.wheel_events(index)
            for time,p,weight in zip(times,coach.track(index)(times),loads):
                if weight<.145:continue
                for i,t in arrivals(cam,time,p):
                    yield [t,time,i,'street','tire edge '+coach.NAMES[index],*p]
        for time,index,strength in coach.bearing_events():
            p=coach.spring_location(np.array([time]))[0]
            for i,t in arrivals(cam,time,p):
                yield [t,time,i,'street','suspension load '+coach.NAMES[8+index],*p]
        for name,details in coach.rut()['loads'].items():
            for event,key in [('enters','wet_from_s'),('leaves','wet_until_s')]:
                a=details[key]
                p=coach.track(coach.NAMES.index(name))(np.array([a]))[0]
                for i,t in arrivals(cam,a,p):
                    yield [t,a,i,'street',name+' '+event+' rut',*p]
        beats=coach.contacts()
        for time,x,y,z,team,leg in beats:
            event='carriage contact %d %s'%(int(team),['FL','FR','HL','HR'][int(leg)])
            for i,t in arrivals(cam,time,[x,y,z]):
                yield [t,time,i,'street',event,x,y,z]
    with open(root/'cue_sheet.csv','w',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['arrival_s','arrival_sample','arrival_frame','emission_s','delay_ms',
                         'shot','stem','source','east_m','up_m','south_m','source_arrival_s','source_sample','in_master'])
        for t,e,i,stem,name,x,y,z in sorted(rows(),key=lambda row:output(row[2],row[0])):
            u=output(i,t)
            writer.writerow([round(u,10),round(u*SR),int(u*24),round(e,10),round(1000*(t-e),6),
                             i,stem,name,round(x,9),round(y,9),round(z,9),round(t,10),round(t*SR),int(stem in manifest['stem_sum'])])
