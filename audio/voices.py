"""Unintelligible human presence, made by modulating anatomical pressure tubes.

All dimensions, segment curves and articulations are procedural. There is no
recorded voice, language model, text or sampled spectral envelope.
"""
import ctypes as ct
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy import signal
from space import F32,lib,SR,ramp
import sources as s

lib.tract.argtypes=[F32,F32,F32,F32,F32,ct.c_int,ct.c_int,ct.c_int]
lib.tract.restype=None
lib.folds.argtypes=[F32,F32,F32,F32,F32,ct.c_int,ct.c_double,ct.c_double,ct.c_double]
lib.folds.restype=None

# Indicative areas in cm², from larynx through pharynx, tongue, teeth, lips.
# These shapes are design choices. Their interpolations are not transcribed
# from a particular speaker. Each person deforms the entire family.
SHAPE=np.array([
 [.58,.77,1.5,2.,2.3,3.2,3.4,3.4,2.9,2.7,2.2,1.3],  # relaxed
 [.51,.78,.68,.88,1.5,2.8,4.8,5.5,5.7,5.2,4.1,3.2],  # open
 [.48,.84,1.9,3.9,5.5,6.1,5.5,2.4,.74,.19,.91,1.7],  # high front
 [.45,.89,2.3,3.2,4.5,4.3,3.8,1.6,1.3,.62,2.2,2.8],
 [.42,.95,1.9,2.2,2.3,3.3,3.8,4.7,3.1,1.7,3.2,3.8],
 [.56,.9,1.13,1.44,1.9,1.76,1.57,2.71,4.03,4.69,2.67,.38],  # round
 [.49,.98,2.2,3.4,4.3,2.2,.66,.28,1.3,3.8,2.1,.21],
 [.58,.73,.68,.89,1.33,1.78,2.36,3.5,4.24,4.91,3.64,1.6],
 [.61,.92,1.57,1.27,1.94,3.35,3.91,3.67,2.82,2.76,2.41,1.28]
])

def gate(t,a,b,attack,release):
    return ramp((t-a)/attack)*ramp((b-t)/release)

def voice(r,d,base,call=False):
    """A breath group with alternating open and constricted gestures."""
    step=96
    t=s.times(d)
    controls=np.arange(len(t)//step+2)*step/SR
    cells=int(np.clip(round(23.5-.037*(base-120)+r.uniform(-1.2,1.3)),19,26))
    u=np.linspace(0,1,cells)
    body=np.interp(u,np.linspace(0,1,7),r.uniform(.81,1.16,7))
    shapes=PchipInterpolator(np.linspace(0,1,12),np.log(SHAPE),axis=1)(u)+np.log(body)
    pulses=max(2,int(round(d*r.uniform(2.65,3.47) if call else d*r.uniform(4.88,6.21))))
    stresses=r.beta(1.2,2.35,pulses)
    focus=r.integers(0,pulses)
    stresses[focus]=1.
    spans=(.46+stresses*1.13+r.uniform(.12,.63,pulses))
    edges=.012+np.r_[0,np.cumsum(spans/spans.sum())]*(d-.027)
    vowel=edges[:-1]+np.diff(edges)*r.uniform(.48,.69,pulses)
    target=r.choice(9,size=pulses,p=[.26,.15,.07,.09,.09,.1,.03,.10,.11])
    if call:target[focus]=r.choice([1,5,7])
    # A casual speaker centralizes short, weak syllables. Full, isolated
    # vowel sounds on every beat make distant groups too intelligible.
    chosen=shapes[target]*(.43+.57*stresses[:,None])+shapes[0]*(.57-.57*stresses[:,None])
    # Coarticulate by interpolating cross sections in log area.
    # The tongue stays near its vowel target during a nucleus. A continuous
    # glide across the entire syllable makes speech sound like a reed.
    left=vowel-.16*np.diff(edges)
    right=vowel+.14*np.diff(edges)
    times=np.r_[0,np.column_stack((left,right)).ravel(),d+.02]
    shapes=np.vstack([shapes[0],np.repeat(chosen,2,axis=0),shapes[0]])
    areas=PchipInterpolator(times,shapes)(controls)
    nasality=np.zeros_like(controls)
    voice=np.zeros_like(controls)
    accent=np.zeros_like(controls)
    hiss=np.zeros_like(controls)
    air=np.zeros_like(controls)
    source=np.zeros_like(controls)
    pitch=np.zeros_like(controls)
    # Release times are never locked to the syllabic grid. Stops build and
    # release pressure, fricatives introduce turbulence and nasals retain
    # voicing even when an oral constriction is effectively closed.
    for j,(a,b) in enumerate(zip(edges,edges[1:])):
        duration=b-a
        v=vowel[j]
        c=controls
        strength=stresses[j]
        width=duration*r.uniform(.135,.273)
        bell=np.exp(-.5*((c-v)/width)**2)
        voice+=bell*(.186+.793*strength)
        accent+=strength*np.exp(-.5*((c-v+.025)/(.062+.23*duration))**2)
        # Narrow inflections move the folds independently of the tongue.
        pitch+=(r.uniform(-.044,.046)+.071*strength)*np.exp(-.5*((c-v+.037)/(.058+duration*.36))**2)
        if j>0 and j!=focus and r.random()<.34:
            source+=.63*gate(c,a-.058,a+.056,.038,.026)
        air+=bell*r.uniform(.004,.018)
        kind=r.choice(['stop','fricative','nasal','liquid','breathy','open'],p=[.25,.25,.12,.14,.16,.08])
        release=a+duration*r.uniform(.11,.32)
        if kind=='stop':
            span=r.uniform(.026,.066)
            envelope=gate(c,release-span-.016,release+.012,.018,.018)
            where=r.choice([.57,.876,1.])
            block=np.exp(-((u-where)/.058)**2)
            areas-=4.9*envelope[:,None]*block
            source+=envelope*r.uniform(.91,1.23)
            burst=r.uniform(.0026,.008)
            hiss+=r.uniform(.0078,.0278)*np.exp(-.5*((c-release)/burst)**2)
            air+=r.uniform(.009,.033)*gate(c,release-.008,release+r.uniform(.024,.066),.008,.023)
        if kind=='fricative':
            start=release-r.uniform(.036,.096)
            envelope=gate(c,start-.008,release+.023,.018,.024)
            areas-=2.85*envelope[:,None]*np.exp(-((u-r.choice([.87,.93,.98]))/.063)**2)
            hiss+=r.uniform(.0027,.0086)*envelope
            source+=envelope*r.uniform(.86,1.21)
        if kind=='nasal':
            envelope=gate(c,release-.087,release+.034,.029,.021)
            areas-=3.1*envelope[:,None]*np.exp(-((u-r.choice([.86,1.]))/.055)**2)
            nasality+=.67*gate(c,release-.116,release+.069,.055,.065)
            source+=.16*envelope
        if kind=='liquid':
            envelope=gate(c,release-.084,release+.049,.05,.041)
            areas-=1.53*envelope[:,None]*np.exp(-((u-r.choice([.64,.85,1.]))/.135)**2)
            source+=.31*envelope
        if kind=='breathy':
            envelope=gate(c,a-.033,release+.033,.023,.031)
            air+=.0333*envelope
            source+=.77*envelope
    # Breath and pitch motion on a slower scale than the local tract.
    def sampled(x):
        return np.interp(t,controls,x)
    envelope=sampled(voice*np.clip(1.-source,.008,1.))*gate(t,0,d,.046,.107)
    # Pitch is governed by a breath-sized laryngeal gesture. The
    # gestures of the tongue and jaw have a much faster clock.
    f0=base*r.uniform(.916,1.118)*s.contour(t,
       [r.uniform(.91,1.04),r.uniform(1.02,1.14),r.uniform(.91,1.03),
        r.uniform(.82,1.02),r.uniform(.831,1.024)])
    if call:f0*=1.+.105*ramp(t/.135)
    f0*=1+sampled(pitch)+.018*s.wander(r,t,9.4)+.0091*s.wander(r,t,88.)
    # Irregular, lower-pressure phrase endings. Equalize neither the
    # individual pulses nor the vowel levels.
    fry=np.clip(1.-envelope*2.9,.0,1.)*ramp((t-.38*d)/(.43*d))
    f0*=np.clip(1.-fry*(.12+.086*s.wander(r,t,73)),.69,1.18)
    strain=np.clip(1.+.091*s.wander(r,t,22.)+.054*s.wander(r,t,122.),.57,1.39)
    air_in=np.maximum(.054,envelope)*strain
    gap=np.clip(r.uniform(.25,.39)-.082*sampled(accent)+.048*s.wander(r,t,15.),.092,.52)
    noise=s.jet(r,t,420,4680)
    flow=np.zeros(len(t),'f')
    lib.folds(flow,f0.astype('f'),air_in.astype('f'),gap.astype('f'),noise.astype('f'),
              len(t),SR,r.uniform(1.31,1.98),r.uniform(.000047,.000134))
    flicker=np.clip(1+.027*s.wander(r,t,131.)+fry*.31*s.wander(r,t,62.),.1,1.57)
    strength=(1.29 if call else r.uniform(.69,1.02))
    phonation=flow*envelope**.59*strain*flicker
    # Turbulence at the glottis and at constrictions of the tongue/lips
    # are separate. Between breath groups only the latter can radiate.
    intake=r.uniform(.0026,.0055)*(.21+.79*envelope)
    breath=noise*(intake+sampled(air)*.17)*(.16+.52*flow)
    # Several speakers use a very soft onset. The glottal gap remains
    # open and a slow jet becomes the principal source. The duct always
    # receives the speaker's own sequence of tongue and jaw gestures.
    leak=(.51 if call else r.beta(4.11,.86))
    drive=(strength*phonation*(1.-leak*.87)+(2.93+6.75*leak)*breath)*gate(t,0,d,.019,.076)
    air_jet=(1.25*sampled(hiss)*s.jet(r,t,1760,7950)+.065*sampled(air)*s.jet(r,t,1620,6380))*gate(t,0,d,.009,.024)
    # Interpolate the tube parameters at 2 ms and again per pressure sample.
    y=np.zeros(len(t),'f')
    area=np.clip(np.exp(areas),.017,8.1)
    lib.tract(y,drive.astype('f'),air_jet.astype('f'),np.ascontiguousarray(area,'f'),
              np.clip(nasality,.0004,1.21).astype('f'),len(t),cells,step)
    y=s.band(y,93,4320)
    # The radiating lip aperture and teeth contribute a leading edge
    # of turbulent flow as a stop opens. A local air path rolls smoothly
    # into the diffuse upper band, leaving the voice's first formants.
    y=.39*y+.82*s.radiation(y,.052)
    return s.unit(y)*gate(t,0,d,.016,.041)

def exhalation(r,t):
    """Turbulent consonant and cloth leakage from one moving person."""
    n=r.integers(2,6)
    pressure=np.zeros_like(t)
    for _ in range(n):
        start=r.uniform(.006,.82*t[-1])
        duration=r.uniform(.041,.195)
        puff=s.times(duration)
        env=np.sin(np.pi*puff/duration)**r.uniform(.68,1.6)
        breath=env*(s.jet(r,puff,298,1670)+.42*s.jet(r,puff,1640,4720))
        s.add(pressure,breath*r.uniform(.13,.8),start)
    return pressure

def mouth(r,span,base,raised=False):
    """Direct vocal radiation and short scatter near the speaker.

    Path lengths include cheek, shoulder, timber and other bodies. The
    solver then moves the whole group from this reference point outdoors.
    """
    t=s.times(span)
    x=voice(r,span,base,call=raised)
    turn=np.clip(s.contour(t,r.uniform(.15,2.58,4)),0.,np.pi)
    facing=(.5+.5*np.cos(turn))**2
    low=s.band(x,0.,r.uniform(1142,1890))
    y=low+(.48+.46*facing)*(x-low)
    y*=np.sqrt(.39+.61*facing)
    # Near-body shadow and partial reflections. Extent of this local
    # kernel is smaller than distance to the group from the listener.
    kernel=np.zeros(round(.086*SR))
    kernel[0]=1.
    for i in range(53):
        d=r.uniform(.19,.59) if i<3 else min(27.,r.gamma(1.63,3.58)+.45)
        k=round(d*SR/s.C)
        kernel[k]+=r.normal()*r.uniform(.081,.26)/(1.+d**.84)
    z=signal.oaconvolve(y,kernel)[:len(t)]
    z+=r.uniform(.26,.62)*exhalation(r,t)
    return s.band(z,171,3410)*gate(t,0,span,.025,.061)

def exchange(r,d,base,call=False):
    """Partly occluded conversations turning away from the receiver.

    A localized group of several independently moving speakers, with
    range spread and pauses for replies. Quiet parts emerge only through
    the geometry and the occasional interruption of other sources.
    """
    t=s.times(d)
    y=np.zeros_like(t)
    # People face one another. Individual phrases cross rather than
    # taking identical turns or synchronizing their onsets to a cut.
    members=r.integers(12,17)
    for j in range(members):
        low=r.random()<.67
        pitch=base if j==0 else r.uniform(98.,158.) if low else r.uniform(171.,238.)
        level=r.uniform(.57,1.05)
        # Depth offset within and behind the group. This additional local
        # displacement remains small compared with group-to-ear travel.
        behind=r.uniform(.027,4.37)
        a=r.uniform(-.94,.61)
        if call and j==0:a=r.uniform(.07,.47)
        k=0
        while a<d-.096:
            raised=call and j==0 and k==0
            duration=r.uniform(.48,.93) if raised else r.uniform(.46,1.29)
            if a+duration>0:
                u=mouth(r,duration,pitch*r.uniform(.941,1.036),raised)
                if raised:u*=1.41
                u*=level/(1.+behind*.08)
                s.add(y,u,a+behind/s.C)
            a+=duration+r.gamma(1.36,.52)
            k+=1
    # Several bodies partly shadow the line of sight. High frequencies
    # are transmitted only by gaps. Use the same losses for each ear.
    # At any moment most mouths face across or away from the group.
    # Pressure from the radiating mouth aperture varies over this scale.
    return s.band(y,218,2420)*gate(t,0,d,.291,.32)
