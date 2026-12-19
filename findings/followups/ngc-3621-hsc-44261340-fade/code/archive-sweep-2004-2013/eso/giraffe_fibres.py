"""Read the OzPoz fibre table of a GIRAFFE/ARGUS raw frame and report the separation of every fibre (ARGUS + sky) from the target."""
import sys, glob, numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
t0 = SkyCoord(169.553735, -32.828286, unit="deg")
for f in glob.glob("raw_giraffe/*.fits*"):
    h = fits.open(f)
    print(h[0].header.get("HIERARCH ESO INS MODE"), h[0].header.get("RA"), h[0].header.get("DEC"))
    t = h["OzPoz_table"].data
    print(t.columns.names)
    ra = [c for c in t.columns.names if c.upper() in ("RA",)]; de = [c for c in t.columns.names if c.upper() in ("DEC",)]
    for row in t:
        rs, ds = row["RA"], row["DEC"]
        c = SkyCoord(float(rs), float(ds), unit="deg")  # OzPoz RA/DEC are in degrees
        print(row["OBJECT"] if "OBJECT" in t.columns.names else "", row["TYPE"] if "TYPE" in t.columns.names else "", rs, ds, "sep=%.1f\"" % c.separation(t0).arcsec)
