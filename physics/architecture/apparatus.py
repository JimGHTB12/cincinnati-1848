"""Reconstruction of plausible fittings of a travelling full-plate outfit.

The support is a three-fork survey stand with sliding inner legs, cinches
and shoe ferrules. The chest holds whole silvered copper plates in a pair
of opposed combs. No commercial maker is assumed.
"""
from math import cos, sin, pi, tau, atan2, hypot
import numpy as np
from mesh import GOLD, IRON, WOOD, CLOTH, PLANK, COAL, loftfaces, rx,ry,rz,ring
from mesh import tint, iron, wood, ash, oak, mahogany, soot
from patina import screw,metal,TARNISH,BRONZE,CARBON
from cabinet import mahogany as board, rail, quilt

WAN=(87,48,29)
ASH=(138,86,47)
OLD=(109,68,32)
BLUED=(56,48,43)
BRIGHT=(181,125,60)
WALNUT=(93,55,36)
# Direct vertical queries into the actual sheet metal. Feet are kept out of
# the turned seams. Negative means a depression relative to the nominal deck.
FOOT_HEIGHT=(-.00505651,.00181489,.00296496)


def timber(m,d,width,depth,c,seed,small=False):
    """Two tapered limbs with a chamfer, old oil and scuffed ends. Their
    local grain runs in the direction of the long cut."""
    rng=np.random.default_rng(seed)
    section=np.array([[-.5,-.35],[-.47,-.44],[-.38,-.5],[.37,-.5],[.466,-.447],[.5,-.34],
                      [.5,.36],[.462,.451],[.389,.5],[-.379,.5],[-.452,.45],[-.5,.371]])
    z=np.r_[0.,.00117,np.linspace(.0031,d-.0032,53),d-.00157,d]
    p=np.broadcast_to(section,(len(z),12,2)).copy()
    zeta=z/d
    taper=(1.-(.365 if small else .102)*zeta**1.71)
    taper[[0,1,-2,-1]]*=np.array([.883,.962,.965,.861])
    p*=np.array([width,depth])*taper[:,None,None]
    p+=rng.normal(0,.000136,p.shape)
    p[:,:,0]+=.00042*np.sin(z[:,None]*6.37)*np.sin(zeta[:,None]*pi)
    p[:,:,1]+=.00017*np.sin(z[:,None]*15.77)*np.sin(zeta[:,None]*pi)
    seats=rng.exponential(.00071,(len(z),12))
    seats[:,[2,3,8,9]]*=.69
    seats=np.minimum(.0019,np.maximum(0,seats-.00153))
    p-=np.sign(p)*seats[:,:,None]*.4
    v=np.dstack((p,np.broadcast_to(z[:,None],p.shape[:2])))
    f=loftfaces(12,len(z),True)
    tones=np.array(c)[None,None,:]*(1+.069*np.sin(z[:,None,None]*9.55)+.051*rng.normal(size=(len(z),12,1)))
    tones*=np.array([.78,1.111,.9,.803,1.122,.915,.88,1.06,.904,1.14,.84,.92])[None,:,None]
    tones+=np.minimum(1,seats[...,None]*637.)*(np.array([162,107,63])-tones)
    tones*=1-.232*np.exp(-np.minimum(z[:,None,None],d-z[:,None,None])/.044)
    k=36
    m.add(v.reshape(-1,3),f,np.clip(tones.reshape(-1,3)[f].mean(axis=1),10,216),k)
    # Incised rub lines beside the draw bands and compression bruises.
    for i in range(41):
        j=rng.integers(1,len(z)-3)
        side=rng.choice([2,5,8,11])
        pts=np.stack((v[j:j+3,side],v[j:j+3,(side+1)%12]),axis=1)
        a=rng.uniform(.037,.673)
        path=pts[:,0]*(1-a)+pts[:,1]*a
        n=(pts[:,0]+pts[:,1])*.5
        n[:,2]=0
        n/=(np.linalg.norm(n,axis=1,keepdims=True)+1e-12)
        cut=path+n*.00019
        span=(pts[:,1]-pts[:,0])*rng.uniform(.009,.049)
        r=np.stack((cut,cut+span*np.array([.15,1,.3])[:,None]),axis=1)
        m.grid(r,(76,42,26) if i%2 else (172,112,62),WOOD)


def band(m,z,w,h,length,seed,thread):
    """Bent strap following both jaws with an over-lap, retaining pin,
    and a separate winding screw. The wood is visible through the collar."""
    with m.at((0,0,z)):
        w*=.5;h*=.5
        rr=min(.007,h*.26)
        p=[]
        for ox,oy,a in [(w-rr,h-rr,0),(-w+rr,h-rr,pi/2),(-w+rr,-h+rr,pi),(w-rr,-h+rr,pi*1.5)]:
            for t in np.linspace(a,a+pi/2,5):
                p.append((ox+rr*cos(t),oy+rr*sin(t)))
        p=np.array(p)
        rings=[]
        for s,k in [(-.5,-.0019),(-.43,.0004),(.39,.0004),(.496,-.0011),(.5,-.0031),(-.49,-.0031),(-.5,-.0019)]:
            rings.append(np.column_stack((p+k*np.sign(p),length*s+.000162*np.sin(np.arange(len(p))*3.32+seed))))
        m.loft(rings,tint(BRONZE,.774+.083*sin(seed)),GOLD,False)
        m.box(.013,h+.00033,0,.021,.0022,length*.91,TARNISH,GOLD)
        for s in [-1,1]:
            m.lathe((s*w,0,0),(s,0,0),[(-.004,.0048),(.001,.0054),(.003,.0036)],BLUED,IRON,18)
        if thread:
            with m.at((0,h,0),rx(-pi/2)):
                m.lathe((0,0,0),(0,0,1),[(-.004,.011),(.005,.011),(.006,.009),(.013,.0078)],TARNISH,GOLD,24)
                m.lathe((0,0,0),(0,0,1),[(.007,.005),(.02,.005),(.022,.008),(.023,.011),(.026,.012),(.03,.0101),(.032,.008)],BRIGHT,GOLD,27)
                for i in range(7):
                    m.rod((0,0,.011+i*.0013),(0,0,.01162+i*.0013),.0056,iron,IRON,16)
                m.rod((-.031,0,.026),(.031,0,.026),.0038,TARNISH,GOLD,17)
                for s in [-1,1]:
                    m.lathe((s*.028,0,.026),(s,0,0),[(0,.004),(.002,.006),(.006,.0056),(.008,.003)],BRIGHT,GOLD,17)


def cheek(m,x,s):
    # Bronze fork forged from flat bar with a round eye. Bolts pass all
    # the way through it and both rails; short pins secure each foot.
    p=np.array([(0.044,-.027),(.047,.022),(.038,.025)] +
               [(.023*cos(t),.023*sin(t)) for t in np.linspace(1.46,4.78,16)] +
               [(.034,-.024)])
    with m.at((s*x,0,0)):
        rows=[np.column_stack((np.full(len(p),u),p*r)) for u,r in [(-.0049,.937),(-.004,.995),(.0043,1),(.005,.958)]]
        m.loft(rows,OLD,GOLD)
        with m.at((s*.0045,0,0),ry(s*pi/2)):
            m.lathe((0,0,0),(0,0,1),[(-.001,.0171),(.0017,.0177),(.0037,.0165),(.0043,.013)],BRONZE,GOLD,40)
            m.lathe((0,0,.0042),(0,0,1),[(0,.011),(.001,.0113),(.002,.0111)],BLUED,IRON,35)
            if s==1:screw(m,(0,0,.006),.0086,.52)
            else:
                m.lathe((0,0,.005),(0,0,1),[(0,.0093),(.007,.0093),(.008,.0082)],tint(BRONZE,.786),GOLD,6)
                m.rod((0,0,.012),(0,0,.014),.0041,BLUED,IRON,22)


def tripod(m):
    with m.at((0,-.176,.304)):
        m.lathe((0,0,0),(0,-1,0),[(-.0054,.143),(-.0048,.147),(-.0021,.149),(.017,.149),(.02,.145),(.021,.141),(.032,.14),(.036,.146),(.051,.146),(.053,.144),(.056,.14),(.057,.113),(.061,.097),(.069,.091),(.079,.088)],WALNUT,WOOD,92)
        with m.at(r=rx(pi/2)):
            metal(m,[(19,145),(20,148),(21.4,149),(27.3,149),(28,148),(29.6,146),(31,145),(31,137)],350,N=164,pitch=1.8)
        for i in range(3):
            with m.at(r=ry(i*tau/3+.33)):
                m.lathe((0,-.054,.102),(0,-1,0),[(-.006,.042),(.001,.046),(.005,.044),(.012,.041)],TARNISH,GOLD,36)
                m.box(0,-.061,.1,.113,.01,.05,OLD,GOLD)
                for s in [-1,1]:
                    with m.at((s*.044,-.066,.086),rx(pi/2)):
                        screw(m,(0,0,0),.0043,.17*i+.823*s)
                # Rotate the longitudinal axis of all three members and
                # clamps together: they cannot drift out of the guides.
                drop=1.323-FOOT_HEIGHT[i]+.0011
                length=hypot(drop,.568)
                with m.at((0,-.101,.118),rx(atan2(drop,.568))):
                    m.rod((-.062,0,0),(.062,0,0),.0084,BLUED,IRON,32)
                    for s in [-1,1]:
                        cheek(m,.053,s)
                        with m.at((s*.0337,0,-.017)):
                            timber(m,.964,.026,.042,tint(ASH,1+.07*s-.053*i),100+3*i+s)
                    with m.at((0,0,.523)):
                        timber(m,length-.578,.041,.047,tint(WAN,.961+.099*i),152+i,True)
                    # Thin spreader tenon keeps the rails parallel.
                    m.box(0,0,.063,.049,.032,.073,WALNUT,WOOD)
                    band(m,.061,.101,.048,.029,712+i,False)
                    band(m,.585,.099,.053,.032,741+i,True)
                    band(m,.852,.096,.051,.024,704+i,False)
                    band(m,.919,.094,.05,.031,764+i,True)
                    # The ferrule embraces the end grain and the forged
                    # reduced iron toe bears directly on the actual deck.
                    band(m,length-.089,.036,.039,.033,881+i,False)
                    m.lathe((0,0,length),(0,0,1),[(-.089,.0226),(-.078,.0225),(-.045,.0193),(-.042,.02),(-.035,.019),(-.011,.0093),(-.004,.0067),(0,.0054)],BLUED,IRON,25)
                    m.rod((-.022,0,length-.067),(.022,0,length-.067),.0048,OLD,GOLD,12)
                    # A small saddle connects each fork back to its hub.
                    for s in [-1,1]:
                        m.beam((s*.052,.036,-.012),(s*.038,-.015,-.055),.011,.016,OLD,GOLD)


def platebox(m):
    """Seven unexposed whole plates. Their long dimension is 8.5 inches.
    Each one rests on cork stops, with both ends captured between fillets."""
    rng=np.random.default_rng(45599)
    m.box(0,.0097,0,.3194,.0194,.231,mahogany,WOOD)
    for s in [-1,1]:
        with m.at((s*.1595,.1107,0),ry(s*pi/2)@rz(pi/2)):
            board(m,.207,.231,.0175,(101,54,34),5274+s,.615,.00118)
        with m.at((0,.1107,.1152*s),ry(0 if s==1 else pi)@rz(pi*.5)):
            board(m,.207,.2845,.0161,(121,63,35),5277+s,.792,.00138)
        # Fine end-dovetail witness lines at the long edges.
        for end in [-1,1]:
            for j in range(5):
                with m.at((s*.15955,.025+j*.0416,end*.1073),ry(s*pi/2)):
                    m.loft([[(-.0071,-.012,d),(.0071,-.009,d),(.0071,.009,d),(-.0071,.012,d)] for d in (-.003,.00031)],tint(WALNUT,.83+.118*cos(j*4+s)),WOOD)
        m.box(s*.1311,.1071,0,.023,.177,.196,(119,68,39),WOOD)
        # Groove widths leave room for the copper sheet and its sleeve.
        for j in range(12):
            with m.at((s*.112,.106,-.089+.016*j),rx(pi/2)):
                rail(m,.019,.011,.172,tint(ASH,.75+.116*sin(2.13*j+s)),71+j+35*s)
        m.box(s*.095,.0219,.003,.013,.0061,.192,(139,91,52),CLOTH)
        # Reinforcing strips wrap around the bottom edge and the cheeks.
        for end in [-1,1]:
            with m.at((s*.137,.112,end*.1155),ry(pi if end<0 else 0)):
                m.box(0,0,.001,.017,.203,.00217,OLD,GOLD)
                for j in [-1,0,1]:
                    screw(m,(0,j*.085,.00216),.00316,j*1.281+s*.8)
        m.box(s*.137,.005,0,.016,.011,.234,OLD,GOLD)
        # Hinges have alternating knuckles with a through pintle.
        m.rod((s*.101-.024,.214,-.116),(s*.101+.024,.214,-.116),.00273,BLUED,IRON,16)
        for j in range(5):
            xx=s*.101+.0092*(j-2)
            m.rod((xx-.00445,.214,-.116),(xx+.00445,.214,-.116),.00532,tint(BRONZE,1+.061*(j%2)),GOLD,19)
        with m.at((s*.101,.197,-.1157),ry(pi)):
            m.box(0,0,.001,.041,.033,.00236,BRONZE,GOLD)
            for j in [-1,1]:screw(m,(j*.0121,-.005,.002),.00316)
        with m.at((s*.1601,.113,0),ry(s*pi/2)):
            # Bail handle, first forged round, then bent to receive
            # the two riveted ears and a darkened grip in the low point.
            for j in [-1,1]:
                m.box(.044*j,0,.001,.023,.038,.003,OLD,GOLD)
                screw(m,(.044*j,.011,.002),.00337)
                m.rod((.044*j,-.005,0),(.044*j,-.005,.011),.0052,BRIGHT,GOLD,18)
            for j in range(30):
                def point(k):
                    t=k*pi/30
                    return .044*cos(t),-.004-.046*sin(t),.011+.005*sin(t)
                m.rod(point(j),point(j+1),.00255,tint(BRONZE,.914),GOLD,8)
            m.rod((-.014,-.048,.016),(.014,-.048,.016),.0046,WAN,WOOD,13)
    for j in [0,1,2,4,5,8,9]:
        # The metal support has semicircular filed corners. Thin independent
        # silver face recesses 0.15 mm from the burnished copper edge.
        with m.at((0,.02495+.1651/2,-.081+.016*j),rx(rng.uniform(-.0047,.0048))):
            for side in (-1,1):
                h=.1651*.5-.00015*(side==1)
                w=.2159*.5-.00015*(side==1)
                z=-.00069 if side<0 else .00031
                outline=[(-w+.0016,-h),(w-.0017,-h),(w,-h+.0017),(w,h-.0016),(w-.002,h),(-w+.002,h),(-w,h-.0016),(-w,-h+.0015)]
                c=tint((171,104,67) if side<0 else (186,184,175),rng.uniform(.882,1.097))
                m.loft([[(x,y,z1) for x,y in outline] for z1 in (z,z+(.00104 if side<0 else .00024))],c,GOLD if side<0 else IRON)
    with m.at((0,.214,-.116),rx(-1.755)):
        with m.at((0,.011,.114),rx(-pi*.5)@rz(pi*.5)):
            board(m,.229,.318,.021,(105,54,33),5109,.71,.00214)
        # Recessed felt-lined lid, fitted inner bead and faded velvet pad.
        m.box(0,-.012,.114,.282,.011,.19,(64,40,29),CLOTH)
        for s in [-1,1]:
            with m.at((s*.146,-.014,.114)):rail(m,.012,.013,.205,WALNUT,412+s)
            with m.at((0,-.014,.114+s*.097),ry(pi/2)):rail(m,.012,.013,.279,WALNUT,401+s)
            with m.at((s*.101,.011,.015),rx(-pi/2)):
                m.box(0,0,.001,.04,.027,.0024,BRONZE,GOLD)
                for j in (-1,1):screw(m,(j*.0128,-.003,.0022),.00317)
        m.box(0,-.013,.22,.028,.005,.019,TARNISH,GOLD)
        for s in [-1,1]:
            m.rod((s*.009,-.014,.224),(s*.009,-.014,.249),.0024,BRONZE,GOLD,11)
        m.rod((-.011,-.014,.248),(.011,-.014,.248),.0024,BRIGHT,GOLD,13)
    with m.at((0,.192,.116)):
        m.box(0,0,.001,.042,.042,.002,OLD,GOLD)
        m.lathe((0,-.003,0),(0,0,1),[(0,.0127),(.005,.0116),(.007,.0085)],BRONZE,GOLD,34)
        m.rod((0,-.003,.006),(0,-.003,.0076),.0041,BLUED,IRON,19)
        m.box(0,-.009,.0077,.0052,.011,.00048,CARBON,IRON)
        for s in [-1,1]:
            for j in [-1,1]:screw(m,(s*.014,j*.014,.002),.00257,s+j*2.55)


def chest_base(m):
    """A pine shipping case supported by runners spanning the folded seams."""
    rng=np.random.default_rng(455)
    for s in [-1,1]:
        with m.at((s*.239,.022,0)):
            rail(m,.079,.048,.482,tint(WALNUT,.881),42+s)
    with m.at((0,.044,0)):
        for i in range(5):
            with m.at((0,.5815,(i-2)*.098),rx(-pi/2)@rz(pi/2)):
                board(m,.0965,.623,.022,tint(oak,rng.uniform(.82,1.027)),927+i,.326,.0026)
        for turn,w,d in [(0,.621,.489),(pi,.621,.489),(-pi/2,.453,.619),(pi/2,.453,.619)]:
            with m.at((0,0,0),ry(turn)):
                m.box(0,.277,d/2-.026,w,.548,.027,tint(wood,.592),PLANK)
                for i in range(5):
                    with m.at((0,.0554+i*.1114,d/2),rz(pi/2)):
                        board(m,.109,w,.019,tint(oak,rng.uniform(.66,1.104)),rng.integers(10000,99999),.215,.0029)
                for s in [-1,1]:
                    xx=s*(w/2-.061)
                    with m.at((xx,.281,d/2+.03)):
                        board(m,.088,.562,.032,tint(wood,rng.uniform(.71,1.17)),rng.integers(10000,99999),.376,.0038)
                    for u in range(5):
                        x=xx+rng.uniform(-.019,.019)
                        y=.055+u*.111+rng.uniform(-.023,.023)
                        m.lathe((x,y,d/2+.029),(0,0,1),[(0,.0063),(.0021,.0061),(.0034,.0043)],tint(iron,.683),IRON,8)
        # Seat the chest over the continuous central log. Leave a
        # leather-covered lens cap and cloth alongside, clear of the hinge.
        with m.at((-.042,.58143,.034),ry(-.35)):
            platebox(m)
        with m.at((.209,.5815,.108)):
            m.lathe((0,0,0),(0,1,0),[(0,.056),(.002,.058),(.024,.0584),(.028,.0576),(.029,.0544),(.024,.053),(.004,.0531)],(66,42,28),WOOD,52,False)
            m.rod((0,.0004,0),(0,.00488,0),.0542,(39,29,25),CLOTH,56)
            for i in range(52):
                a=tau*i/52
                b=tau*(i+.58)/52
                m.rod((.056*cos(a),.0277,.056*sin(a)),(.056*cos(b),.0277,.056*sin(b)),.00061,(131,99,62),CLOTH,5)
        with m.at((.214,.583,-.11),ry(.123)):
            u,v=np.meshgrid(np.linspace(-1,1,21),np.linspace(-1,1,26))
            for layer in range(5):
                y=.0027+layer*.0047+.0013*np.sin(v*7.73+u*3.61)+.00085*np.cos(u*13.27-v*4.08)
                y+=.0041*np.exp(-((v-(-1)**layer)/.133)**2)
                p=np.stack((u*.058+.0014*np.sin(v*8)+layer*.0003,y,v*.074+layer*.00149+.0031*np.cos(u*4.89)),axis=2)
                quilt(m,p,(144,118,87),CLOTH,True)
                for j in range(20):m.rod(p[-1,j],p[-1,j+1],.00153,(126,107,89),CLOTH,6)
