"""Offsets of the 2014-2018 DECam points from the orbit fitted to 2025-2026 data only, in units of the clone ellipse.
python blind_check.py TRACK.npz PSV OUT.json"""
import json, math, sys
from pathlib import Path
import numpy as np
from astropy.time import Time
sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbit as O
from els_track import NTrack

tr = NTrack(sys.argv[1])
rows = [r for r in O.parse_psv(sys.argv[2]) if r["obsTime"] < "2019"]
out = []
for r in rows:
    mjd = Time(r["obsTime"].rstrip("Z"), scale="utc").mjd
    us = tr.clones(mjd, 300)[:, 0]
    ra, dec = np.degrees(np.arctan2(us[:, 1], us[:, 0])) % 360, np.degrees(np.arcsin(us[:, 2]))
    e = ((ra - ra[0] + 180) % 360 - 180) * math.cos(math.radians(dec[0])) * 3600
    n = (dec - dec[0]) * 3600
    C = np.cov(np.stack([e[1:], n[1:]])) + np.eye(2) * float(r["rmsRA"]) ** 2
    oe = ((float(r["ra"]) - ra[0] + 180) % 360 - 180) * math.cos(math.radians(dec[0])) * 3600
    on = (float(r["dec"]) - dec[0]) * 3600
    v = np.array([oe, on])
    z = float(np.sqrt(v @ np.linalg.solve(C, v)))
    w, V = np.linalg.eigh(C)
    # offset along and across the major axis
    along, across = float(v @ V[:, 1]), float(v @ V[:, 0])
    out.append(dict(t=r["obsTime"], band=r["band"], dE=round(oe, 2), dN=round(on, 2), sig_major=round(float(np.sqrt(w[1])), 2),
                    sig_minor=round(float(np.sqrt(w[0])), 2), along=round(along, 2), across=round(across, 2), mahal=round(z, 2)))
    print(out[-1])
Path(sys.argv[3]).write_text(json.dumps(out, indent=1))
