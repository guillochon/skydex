"""Clock, phase and barycentric helpers."""
import json,io,numpy as np,pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
import astropy.units as u
from astropy.utils import iers; iers.conf.auto_download=False
P0=1.2628; T0=2459000.0   # fixed reference clock (orbital)
C=SkyCoord(103.555981,-10.760630,unit='deg')
def bjd(jd,scale='utc'):
    t=Time(jd,format='jd',scale=scale,location=EarthLocation.from_geodetic(0,0)); return (t.tdb+t.light_travel_time(C)).jd
def yr(t): return 2000+(np.asarray(t)-2451544.5)/365.25
occ=lambda t:1.46+13.01*(yr(t)-2020)-2.4605*(yr(t)-2020)**2   # minutes, clock from the Harvard-plate follow-up
PH0=.8255   # template phase of the deeper minimum
ph=lambda t:((t-occ(t)/1440-T0)/P0-PH0)%1   # 0 = deeper minimum
