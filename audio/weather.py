"""Atmosphere used by every acoustic delay and source, SI units."""
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
CONTRACT=ROOT/'inputs/world_contract_v7.json'
WEATHER=json.loads(CONTRACT.read_text())['weather']
TEMP=float(WEATHER['temperature_C'])
RH=100*float(WEATHER['relative_humidity_estimate'])
PRESSURE=98.83 # Site pressure, kPa, inferred from reanalysis. Not a barometer observation.
WIND=np.asarray(WEATHER['wind10m_mps'],float)
SPEED=np.linalg.norm(WIND)

def sound_speed(temp=TEMP,humidity=RH,pressure=PRESSURE):
    """Small-signal speed from an ideal air/water-vapor mixture."""
    t=temp+273.15
    x=humidity*.01*101.325/pressure*10**(-6.8346*(273.16/t)**1.261+4.6151)
    cp=29.11*(1-x)+33.54*x
    gas=8.3144626
    molar_mass=.02896546*(1-x)+.01801528*x
    return np.sqrt(cp/(cp-gas)*gas*t/molar_mass)

C=sound_speed()
def elevation(x,z):
    # North-bank grade from the director. South beach approximated near Newport.
    apron=.15*np.clip(-z,0,76)+.065*np.clip(-z-76,0,64)+.03*np.maximum(-z-140,0)
    return apron+.052*np.maximum(0,z-(432-.233*(x-290)))

def wind_ratio(point):
    """Power-law boundary layer, smoothly sheltered by decks and town canopy."""
    x,y,z=np.moveaxis(point,-1,0)
    h=np.maximum(.13,y-elevation(x,z))
    canopy=np.clip((-z-63)/40,0,1)*np.clip((21-h)/13,0,1)
    hulls=np.clip(1-abs(z-13)/12,0,1)*np.clip((11-h)/7,0,1)
    return np.minimum(1.38,(h/10)**.14)*(1-.58*canopy)*(1-.46*hulls)

def projected_flow(a,b):
    """First-order line integral of advection, in square metres per second.

    Evaluate a three-node Gaussian quadrature along each straight ray. The
    direction changes at the specular point in a water reflection.
    """
    a,b=np.asarray(a),np.asarray(b)
    dp=b-a
    mid=a+.5*dp
    arm=.3872983346207417*dp
    weight=(5*(wind_ratio(mid-arm)+wind_ratio(mid+arm))+8*wind_ratio(mid))/18
    return (dp@WIND)*weight

def flight(a,b,d,hit=None):
    advection=projected_flow(a,b) if hit is None else projected_flow(a,hit)+projected_flow(hit,b)
    return d/(C+advection/np.maximum(d,.01))
