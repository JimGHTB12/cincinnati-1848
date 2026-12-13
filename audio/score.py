"""Sunday, 13:55 local mean time. Coordinates [east, up, south] in metres.
Levels are acoustic design hypotheses referred to one metre, not measurements.
"""
import numpy as np
from inputs.contacts import positions, bed, carriage as street_travel
from space import SR, HERE, N, D, at, ramp, binaural, hill, town
import sources as s
import coach
import deck as planks
import volume
import microflow
import skiff
import messenger
import district
import liquid
import swash
import steam as engine
import voices
import pedestrians
import soles
import contact_sound as motion

def line(p,v,epoch=0):
 return lambda t: np.array(p)+(t[:,None]-epoch)*np.array(v)

def carriage(t):
 x=-40+np.array([street_travel(u) for u in t])-street_travel(42)
 return np.stack((x,np.full_like(t,13.48),np.full_like(t,-108)),axis=1)

class Score:
 def __init__(self,camera,seed=18480924,volumetric=True):
 self.cam=camera
 self.volumetric=volumetric
 self.seed=seed
 self.events=[]
 self.info={}
 def track(self,name):
 print('Synthesizing',name,flush=True)
 self.name=name
 self.y=np.zeros((N,2),'f')
 self.r=np.random.default_rng([self.seed,*name.encode()])
 def emit(self,label,x,time,p,db,paths=('direct','water','row','front'),valley=False):
 # Level choices for the light breeze and the close shot of Broadway.
 if self.name=='river' and 5<=time<24: db-=26.75
 if self.name=='river' and label=='bank & hull wavelets' and time<5: db-=31.2
 if self.name=='river' and label=='bank & hull wavelets' and time>=25:db-=5.2
 # Lower wake radiation as the skiff comes under the lee of the packet.
 # Keep the source positions separate so the two rails remain distinct.
 if self.name=='yawl':
 db-=30.35
 if time>=17.:db-=2.4 if label.endswith('bow') else 3.9
 if self.name=='street' and label.startswith('carriage team'):db-=35.25
 if self.name=='street' and label.startswith('iron tire'):db-=35.7
 if self.name=='street' and label.startswith('rein'):db-=38.5
 if self.name=='street' and label.startswith('harness'):db-=37.8
 # 60 dB SPL is the internal reference one-metre level.
 x=s.band(x,33,17750)
 fade=min(round(SR*.035),len(x)//5)
 x[:min(fade,36)]*=ramp(np.linspace(0,1,min(fade,36)))
 x[-fade:]*=ramp(np.linspace(1,0,fade))
 x=(s.unit(x)*10**((db-60)/20)).astype('f')
 if self.name=='apparatus':paths=(*paths,'slate')
 if self.name in ('life','street','footsteps'):
 paths=(*paths,'pavers','apron')
 if self.name in ('bronze','two_oclock') or label.startswith('Fourth Street'):
 paths=(*paths,'terrace')
 if self.name in ('life','street') and not callable(p) and -76<=p[2]<6:
 paths=(*paths,'quay1','quay2','quay-2','quay3','quay-3')
 edit=.34 if self.name=='street' else (.48 if self.name in ('breeze','river','bronze') else .135)
 if label.startswith('Fourth Street 40 heel') and time>51.9:
 # The final footfall reaches the departing street listener
 # more than 18 ms beyond the cut. Keep it out of that overlap.
 edit=.007
 if 'service bell' in label or 'oclock' in label:
 # Use a distributed attack on the service bell. The delayed returns
 # still follow the visible facade normals, distance and air loss.
 toll=self.name=='bronze' and time>0
 attack=round((.036 if toll else .004)*SR)
 x[:attack]*=ramp(np.linspace(0,1,attack))
 self.y+=(1.87 if toll else 1.32)*town(x,time,p,self.cam,self.seed+len(self.events))
 extra_paths=[]
 if self.volumetric:
 # The mesh contributes its open-subtracted field and removes
 # the overlapping low-band 1st image. No second direct path.
 extra=volume.delta(label,x,time,p,self.cam,self.name)
 if extra is not None:
 if extra.shape!=(N,2) or extra.dtype!=np.float32 or not np.isfinite(extra).all():
 raise ValueError('Invalid supplemental pressure '+label)
 self.y+=extra
 detail=('packet waveguide' if label in volume.HITS else
 'yawl cavity' if self.name=='yawl' else 'diffuse valley')
 extra_paths.append(detail)
 if self.name=='yawl' and label.startswith('filming yawl '):
 # Film pressure radiates from wet portions of each strake.
 # The independent structural load above keeps its full scale.
 shot=3 if time<self.cam.takes[4][0] else 4
 x=skiff.couple(x,shot,skiff.NAMES.index(label.split()[-1]),time)
 self.y+=binaural(x,time,p,self.cam,paths,edit=edit)
 if valley:self.y+=hill(x,time,p,self.cam,self.seed+len(self.events))
 xyz=at(p,np.array([time,time+len(x)/SR]))
 self.events.append(dict(stem=self.name,source=label,emission_s=float(time),
 duration_s=round(len(x)/SR,6),xyz_start=xyz[0].tolist(),
 xyz_end=xyz[1].round(4).tolist(),design_db_at_1m=db,paths=list(paths)+extra_paths+(['hill'] if valley else [])+(['town'] if 'service bell' in label or 'oclock' in label else [])))
 def breeze(self):
 r=self.r
 # Coherent low-frequency pressure, partially decorrelated at ear spacing.
 t=s.times(D)
 u=np.clip(1+.22*s.wander(r,t,.38)+.052*s.wander(r,t,3),.33,1.65)
 common=s.unit(s.band(s.wind(r,D),83,331))
 for i in range(2):
 close=s.unit(s.band(s.wind(r,D),180,1460))
 self.y[:,i]=self.cam.local((.000229*common+.000131*close)*u**.75)
 self.y+=.5*microflow.render(self.cam)
 # Shared pressure calibration at the ears. Edge dipoles below
 # are independent emitters with their own propagation.
 self.y*=np.float32(10**(-1.9/20))
 self.events.append(dict(stem=self.name,source='local turbulent pressure at ears',
 emission_s=0,duration_s=D,paths=['distributed near field']))
 for p,db in [([286,18.5,508],31.6),([293,19,513],29.8),([291.06,20,510.52],21.7)]:
 self.emit('Newport roof and tripod edges',s.band(s.wind(r,10),104,1420),-1,p,db-25.65,('direct',))
 for a,b,p,db in [(7,25,[38,4,19],38.4),(20,33,[17,10,17],42.6),
 (30,47,[19,18,-75],53),(30,54,[-30,25,-135],55),
 (45,54,[-302.,35.4,-553.37],54),(45,54,[-325.2,36.,-512.03],49)]:
 self.emit('air through rails and eaves',s.band(s.wind(r,b-a),129,2190),a,p,db-28.6,('direct',))
 for t,p,db,size in [(1.27,[286.5,18.6,507.5],17,1.55),
 (4.29,[294,19.4,509.5],16,.68),
 (12.42,[73,4,24],43,1.63),
 (23.42,[18,7.2,18.1],39,.96),
 (26.38,[16.1,7.6,18.9],36,2.1),
 (31.36,[14.2,15.5,-72.4],42,1.8),
 (37.13,[23.5,15.7,-72.4],43,.9)]:
 self.emit('canvas edge shifting',s.fabric(r,size),t,p,db-28.9,('direct',))
 for a,b,p,db in [(-1,9,[306,14,501],36),(-1,9,[278,11,513],32),
 (44,53,[24,24,-127],37),(51,61,[563,6,393],35),
 (50,61,[588,8,384],33)]:
 self.emit('leaves in a light wind',s.band(s.canopy(r,b-a),407,3500),a,p,db-31.1,('direct',))
 def river(self):
 r=self.r
 for x,z,a,b,db in [(278,434,-3,10,63),(332,422,-3,10,62),(218,448,-3,10,61),
 (26,19,5,35,56),(49,19,6,27,49),(56,17.5,6,27,50),(5,18,7,33,56),
 (91,19,5,33,57),(118,17,6,32,56),(0,1,25,53,55),(25,.5,24,54,56),
 (-36,1,26,50,55),(120,18,43,61,62),(178,18,45,61,61),(240,16,50,61,60)]:
 if 5<=a<11 and z>12:
 boat='GEN WORTH' if x<16 else ('EMBASSY' if x<71 else 'CAR OF COMMERCE')
 z=district.riverward(boat,x)+.084
 # Small, radiating patches at the three moored packets
 # and shallower landing stones have different efficiencies.
 plank=5<=a<11 and z>12
 if plank:db-=6.4
 if z<2:db-=7.7
 self.emit('bank & hull wavelets',s.ripple(r,b-a,plank=plank),a,[x,.085,z],
 db-(18 if z<2 else (14 if a>39 else 3.1)),('direct','water'))
 # Distributed small breaking wavelets visible in the open foreground.
 for x,z,a,b,db in [(79,59,7,15,36),(67,45,10,19,42),(86,51,8,16,39),
 (46,28,15,25,35),(23,27,22,32,38),(168,237,50,58,48),
 (148,253,51,61,48),(130,229,50,61,49)]:
 self.emit('scattered river ripples',s.ripple(r,b-a,.61,plank=a<25),a,line([x,.06,z],[-.62,0,-.029],a),
 db-(14 if a>45 else 8),('direct','water'))
 # Gentle wakes at the Kentucky strand and the wheels at rest in the shallows.
 for x,start,path,level in swash.sounds(r):
 self.emit('Kentucky wetting front',x,start,path,level,('direct','water'))
 for t,p,v in motion.crossings():
 up=v[1]>0
 self.emit('Kentucky hoof '+('leaves water' if up else 're-enters water'),
 liquid.paw(r,v),t,p,19.4 if up else 22.4,('direct','water'))
 # Kentucky cart is below the far-bank bed, even though impacts are modelled.
 times=np.arange(0,16,.002)
 feet=np.asarray([positions(u) for u in times])
 for leg in range(4):
 foot=feet[:,leg]
 above=foot[:,1]-.002
 for i in np.flatnonzero((above[:-1]>0)&(above[1:]<=0)):
 dt=.002*above[i]/(above[i]-above[i+1])
 x,_,z=foot[i]+dt/.002*(foot[i+1]-foot[i])
 hit=times[i]+dt
 if bed(x,z)>0:continue
 self.emit('Kentucky shallows hoof '+str(leg),s.lap(r,.33,.88),hit,
 [x,.055,z],47.5,('direct','water'))
 for i in (4,5):
 f=feet[:,i]
 wet=ramp(-f[:,1]/.08)
 t=s.times(16)
 self.emit('Kentucky wheel swash',s.lap(r,16,.44)*np.interp(t,times,wet)*ramp((16-t)/1.5),
 0,lambda t:np.stack((np.interp(t,times,f[:,0]),t*0+.04,np.interp(t,times,f[:,2])),axis=1),
 41,('direct','water'))

 def yawl(self):
 r=self.r
 for shot,start in ((3,8.),(4,17.)):
 for index,db in enumerate((0,36.2,28.1,28.5,26.7)):
 if index==0:continue
 p=skiff.POINTS[index]+[0,0,.066]
 path=skiff.position(shot,p)
 self.emit('filming yawl '+skiff.NAMES[index],skiff.wake(r,shot,index),start,path,
 db-(8.75 if shot==3 else 0),('direct','water'))
 for t,db in [(17.68,32),(20.23,30),(22.13,31)]:
 self.emit('yawl under load',s.creak(r,r.uniform(.18,.52)),t,
 skiff.position(4,[.45,.15,.46]),db-14,('direct','water'))

 def timber(self):
 r=self.r
 for i,(t,p,db) in enumerate([(9.12,[64,2,16],59),(11.38,[45,4,18],54),
 (14.6,[60.3,1.9,19],52),(16.48,[52,2.2,17],42),(18.26,[46,1.2,18.7],40),
 (19.85,[35,3,19.2],32),(21.86,[41,1.7,18],28),(23.49,[19,4,17],46),
 (26.35,[22,2,18],51),(28.29,[28,2,14],49),(30.44,[43,7,17],39),
 (34.73,[53,2.3,4],62),(39.47,[61,1,3],60)]):
 rope=i%3==0
 self.emit('hawser slip' if rope else 'frame strain',s.creak(r,r.uniform(.23,.62),rope),t,p,db-(25.7 if t<23 else 23.7))
 if i%4==0 and t<9.:
 self.emit('strain release',s.touch(r,'wood',.76),t+.62,p,db-23)
 # The coil landing already drives the planks near 27.58. The
 # yawl is passing an idle packet. Avoid independent hammer blows.
 self.emit('plank responds to passing wave',s.creak(r,.34),12.64,
 [64.5,1.82,14.45],31.4)
 for a,p in [(10.9,[66.2,1.7,7]),(25.27,[18,2,10])]:
 for j in range(2):
 self.emit('ring chatter',s.touch(r,'brass',1.31),a+j*r.uniform(.046,.11),p,35.5-5*j)
 # Crew. A pause as the deckhand follows the yawl.
 for a,d,db in [(17.26,.58,44),(17.91,.19,36),(21.32,.67,41),(22.02,.18,35)]:
 self.emit('hemp through hand',s.hand_rope(r,d),a,messenger.track(0) if a>18 else [38.857,5.73,18.65],db-22.0)
 # A hand gathers the line while the boat remains nearly level.
 # There is no measured collision with a cleat during the approach.
 # The worker plants his lead shoe and rocks onto his toes.
 self.emit('guard steps toward river',planks.step(r,[38.857,4.983,18.756],0,"guard"),19.506,
 [38.857,4.983,18.756],16.3,('direct','water'))
 # The shot follows the loop through its fall.
 for label,x,a,p,db in messenger.cast(r):
 paths=('direct','row','hull') if not label.startswith('returning bead') else ('direct','water')
 self.emit(label,x,a,p,db,paths)
 self.emit('hoist hemp coil',s.hand_rope(r,.78),24.59,[55.81,8.11,15.424],16.1,('direct','deck'))
 for j,a in enumerate((25.38,26.02,26.59,27.21,27.95,28.49,29.093)):
 p=[55.81+.457*j,7.68,15.42-.015*j]
 strength=[-2.7,-.3,-5.7,1.3,-5.5,-1.4,-3.8][j]
 self.emit('crew carrying coil',planks.step(r,p,j,'crew'),a,p,
 19.9+strength,('direct','deck'))
 for a,db in [(27.58,21.8),(27.80,13.3)]:
 p=[57.55,7.71,15.41]
 self.emit('coil settles on plank',planks.falling_coil(r,p,a>27.7),a,p,db,('direct','deck'))
 # Specific to. Camera at walking height on the starboard deck.
 deck=self.cam.curve_at(26)
 eye=deck(26)[:3]
 if abs(eye[1]-9.24)<.22 and abs(eye[2]-16.88)<.32:
 for j,u in enumerate((.13,.91,1.66,2.41,3.22,3.97,4.75,5.46,6.19,6.99,7.81)):
 a=23+u
 x,y,z=deck(a)[:3]
 p=[x+.17,7.67,z+.102*(-1)**j]
 self.emit('observer on deck '+('L' if j%2 else 'R'),planks.step(r,p,j),a,
 p,3.7+r.uniform(-5.4,1.1),('direct','deck'))
 self.emit('Gen Worth swab on plank',planks.swab(r),16.98,planks.swab_position,
 13.4,('direct','water'))
 def pinion(self):
 r=self.r
 paths=('direct','slate')
 self.emit('linen cuff approaching',motion.cuff(r,.56),.77,
 motion.sleeve,-8.1,paths)
 index_on,index_off=motion.finger_intervals()
 thumb_on,thumb_off=motion.finger_intervals(True)
 self.emit('index loads knurl',motion.pads(r,.118),index_on,
 motion.finger_position,-10.25,paths)
 self.emit('thumb on opposing rim',motion.pads(r,.103,True),thumb_on,
 lambda t:motion.finger_position(t,True),-12.4,paths)
 self.emit('rack and lens carrier',motion.rack(r),1.26,
 motion.carriage_position,2.45,paths)
 self.emit('index slip on brass',motion.micro_slip(r),index_on,motion.finger_position,-12.1,paths)
 self.emit('thumb slip on brass',motion.micro_slip(r,True),thumb_on,
 lambda t:motion.finger_position(t,True),-13.6,paths)
 self.emit('thumb releases pinion',motion.pads(r,.096,True,True),thumb_off-.058,
 lambda t:motion.finger_position(t,True),-10.4,paths)
 self.emit('index leaves pinion',motion.pads(r,.087,False,True),index_off-.058,
 motion.finger_position,-10.1,paths)
 self.emit('thumb brushes brass flank',motion.micro_slip(r,True,True),motion.brush_interval()[0],
 lambda t:motion.finger_position(t,True),-15.6,paths)
 self.emit('retreating cuff',motion.cuff(r,.47),1.93,
 motion.sleeve,-9.2,paths)
 def apparatus(self):
 r=self.r
 p=[291.06,20,510.52]
 self.emit('dark slide friction',s.friction(r,.49,'slide'),1.11,p,38,('direct',))
 self.emit('mahogany stop',s.touch(r,'wood',1.72),1.57,p,40,('direct',))
 self.emit('brass latch',s.touch(r,'brass',1.5),1.59,p,35,('direct',))
 for t,db in [(6.036,37),(6.086,33)]:
 self.emit('lens cap & wooden mount',s.touch(r,'wood',1.52),t,p,db,('direct',))
 def street(self):
 r=self.r
 beats=coach.contacts()
 self.info['carriage_contacts']=len(beats)
 self.info['carriage_file']='inputs/ground_contacts.csv'
 for team in (0,1):
 for leg in range(4):
 events=beats[(beats[:,4]==team)&(beats[:,5]==leg)]
 if not len(events):continue
 y=np.zeros(N)
 for when,*_ in events:
 impact=coach.team_impact(r,when,team,leg)
 s.add(y,impact,when)
 for lift in coach.rolloffs(team*4+leg):
 wet=coach.wet(coach.NAMES[team*4+leg],lift)
 s.add(y,s.toe_off(r,wet)*r.uniform(.027,.089)*(.67 if wet else 1.),lift-.081)
 self.emit(f'carriage team {team} leg {leg}',y,0,coach.track(team*4+leg),
 55+(leg<2),('direct','front'))
 for wheel in range(8,12):
 self.emit('iron tire '+coach.NAMES[wheel]+' and axle',coach.roll(r,wheel),0,
 coach.track(wheel),55.6,('direct','front'))
 self.emit('spring and axle under load',coach.spring_motion(r),35,
 coach.spring_location,17.65,('direct','front'))
 for part in coach.rut()['loads']:
 a,p,y=coach.wash(r,part)
 self.emit('shallow rut '+part,y,a,p,22.35 if part.startswith('wheel') else 23.8,
 ('direct','front'))
 for a in [31.5,38.1,41.82]:
 p=carriage(np.array([a]))[0]+[0,1.35,0]
 self.emit('harness',s.touch(r,'brass',.96),a,p,49,('direct','front'))
 for a,d,db in [(39.73,.25,49),(42.78,.32,53),(44.94,.26,46)]:
 self.emit('rein hardware',s.harness(r,d),a,lambda t:carriage(t)+[.55,1.49,-.45],
 db,('direct','front'))
 self.emit('carriage horse exhale',s.horse_breath(r,.86),42.17,
 lambda t:carriage(t)+[1.48,1.59,-.56],22.2,('direct','front'))
 self.emit('dray horse exhale',s.horse_breath(r,.62),35.87,
 [33,11.02,-62],39.,('direct','row','front'))
 # Independent, irregular soles on paving. The leading pair are above
 # the awning shadow, with a separate off-frame pedestrian nearer the mic.
 for a,p,steps,db in [(31.85,[17,11,-63],7,47),(40.67,[-12,13,-86],5,45)]:
 for j in range(steps):
 foot=s.step(r)
 self.emit('boot on stone',foot,a+.55*j+r.uniform(-.038,.036),np.array(p)+[.64*j,0,0],
 db-19.3+r.uniform(-3.6,1.1),('direct','row','front'))
 # The eye track in is tied to stance, with the observer stepping
 # just ahead of the projected head on opposite sides of the path.
 curve=self.cam.curve_at(34)
 if abs(curve(34.)[1]+.15*curve(34.)[2]-1.61)<.35:
 for label,x,a,p,db in pedestrians.observer_soles(r):
 self.emit(label,x,a,p,db,('direct','row'))
 shore=self.cam.curve_at(54.)
 if shore(54.)[0]>545:
 self.emit('standing Kentucky horse breath',s.horse_breath(r,.84),55.94,[565.65,1.29,361.25],28.1,('direct','water'))
 self.emit('Kentucky trace shifts',s.hand_rope(r,.35),54.86,[563.87,1.4,363.03],24,('direct','water'))
 for j,u in enumerate((.13,.91,1.66,2.41,3.22,3.97,4.75,5.46,6.19,6.99,7.81)):
 a=52+u
 x,y,z=shore(a)[:3]
 p=[x-.18,y-1.57,z+.115*(-1)**j]
 self.emit('soft sole on Kentucky bank',liquid.mud(r),a,p,
 3.8+r.uniform(-5.,1.1),('direct','water'))
 for a,p in [(32.7,[21,14,-73]),(35.4,[30,15,-74]),(37.72,[21,11,-69])]:
 self.emit('canvas and cloth',s.fabric(r,r.uniform(.52,1.27)),a,p,29.7,('direct','row','front'))
 def footsteps(self):
 for label,x,a,p,db in pedestrians.barrow_sound(self.r):
 self.emit(label,x,a,p,db,('direct','row','front'))
 for label,x,a,p,db in pedestrians.gestures(self.r):
 paths=('direct',) if label.startswith('Fourth') else ('direct','row','front')
 self.emit(label,x,a,p,db,paths)
 for label,x,a,p,db in soles.supplemental_gestures(self.r):
 self.emit(label,x,a,p,db,('direct',))
 def life(self):
 r=self.r
 # No passing chirp at the bow. The faint shore-side replies are
 # plausible distant calls, on #39's optional open-water trajectories.
 for index,t,db in [(1,53.18,31.2),(2,57.24,28.1)]:
 self.emit('swallow over water '+str(index),s.swallow(r,index==2),t,s.birdpath(index),
 db,('direct','water'))
 # Isolated, off-axis knots of conversation. The street voices below
 # live far enough apart to carry independent delays at each ear.
 for t,d,p,base,db in [
 (1.34,2.92,[252,11,473],126,43.1),(4.68,2.14,[277,13,462],147,41.),
 (8.73,3.14,[-7,5,11],147,48.),(12.76,3.06,[97,4,8],132,45.6),
 (15.42,3.46,[16,5,2],145,41.),(18.86,2.35,[86,5,12],124,34.),
 (21.89,2.7,[16.1,6.3,8],132,41.),(23.95,3.26,[78,3,15],154,44.4),
 (26.41,2.62,[39,5.74,18.2],128,30.6),(27.3,3.04,[69,2,4],166,41.8),
 (29.8,3.06,[-11,14.6,-82],121,46.),(31.96,3.29,[28,12.8,-72],168,43.2),
 (34.76,3.22,[-12,11,-63],107,44.7),(36.4,3.4,[19,13,-74],134,41.6),
 (39.79,3.86,[-14,14.7,-103],137,39.8),(43.06,3.35,[-41,15.6,-127],177,38.),
 (46.93,4.85,[-227,29.32,-539.8],139,47.7),
 (51.63,3.98,[421,7.24,368],132,49.),(54.1,4.74,[397,10,356],178,46.3)]:
 projected=t in (8.73,23.95)
 label='distant wharf call amid voices' if projected else 'distant conversation'
 self.emit(label,voices.exchange(r,d,base,call=projected),t,p,db-(13.9 if projected else 18.1),
 ('direct','row','front','alley1','alley-1','alley2','alley-2'))
 if self.cam.curve_at(48)(48)[2]<-300:
 # The closest conversation stops during the glance toward the tower.
 self.emit('Fourth Street exchange before glance',voices.exchange(r,1.54,127),45.49,
 line([-297.3,29.14,-538.49],[.85,0,0 ],46.),17.6,('direct',))
 self.emit('Fourth Street threshold',voices.exchange(r,2.56,132),48.67,
 [-250.898,29.74,-550.69],30.8,('direct',))
 self.emit('Fourth Street exchange resumes',voices.exchange(r,1.85,179),50.34,
 line([-293.6,29.14,-539.36],[.79,0,0],50.34),16.95,('direct',))
 def bronze(self):
 r=self.r
 west=self.cam.curve_at(48)(48)[2]<-300
 for time,prime,p,db in [(-6.21,351,district.XAVIER,83.5),
 (46.64 if west else 45.82,286,district.CLOCK,53.9 if west else 67.8)]:
 self.emit(('St Xavier' if time<0 else 'Second Presbyterian')+' distant service bell (hypothetical)',s.bell(r,prime,13),time,p,db,valley=True)
 def steam(self):
 r=self.r
 # An offscreen vessel. Never tied to the idle Embassy or her neighbours.
 for side in (-1,1):
 p=line([-612,19,101+side*2.55],[1.55,0,0],0)
 self.emit('underway stack exhaust',engine.cough(r,23,side),4,p,67.8,valley=False)
 self.emit('underway valve',s.vent(r,6,.082),
 12,line([-603,9,104],[1.55,0,0]),68.3)
 self.emit('Queen City roof vent',s.vent(r,1.53,.043),33.60,
 [73.45646,29.79199,-91.05492],63,('direct','front'))
 def packet_vents(self):
 r=self.r
 for label,center,a,b,db in [('Gen Worth',[-22.48,11.24,17.70],10.7,13.35,50),
 ('Gen Worth',[-22.48,11.24,17.70],18.01,20.31,44.7),
 ('Highland Mary',[-143.75,10.96,9.85],38.56,40.86,49)]:
 u=s.times(b-a)
 puff=s.vent(r,b-a,.058)*np.exp(-((u-.54*(b-a))/.54)**2)
 self.emit(label+' relief',puff,a,center,db-15.35)
 for stack in district.geometry('packet_emitters'):
 if stack['id']!='GEN WORTH':continue
 db=39. if stack['side']==1 else 40.
 self.emit('Gen Worth banked coal draft',s.stack_draft(r,26),6,stack['xyz'],db-10.2,
 ('direct','water'))
 def whistle(self):
 self.emit('offscreen single steam whistle',engine.whistle(self.r,1.63,(.478,)),53.04,
 line([-650,17,170],[2.4,0,0]),107,valley=True)
 def chime(self):
 r=self.r
 self.emit('three-cup steam whistle, conjectural',engine.whistle(r,2.15),52.93,
 line([-650,17,170],[2.4,0,0]),107,valley=True)
 def two_oclock(self):
 r=self.r
 p=district.CLOCK
 for t in (45.6,49.18):
 self.emit('two oclock, editorial time jump only',s.bell(r,286,12,swing=False),t,p,72. if self.cam.curve_at(48)(48)[2]<-300 else 89,valley=True)

ACTIVE=('breeze','river','yawl','timber','pinion','street','footsteps','life','bronze','steam','packet_vents')
OPTIONS=('apparatus','whistle','chime','two_oclock')
GROUPS=ACTIVE+OPTIONS
