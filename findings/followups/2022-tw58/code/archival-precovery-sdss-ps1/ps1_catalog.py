"""Catalog search of PS1 DR2: low-detection-count objects near the N-body predicted path, 2010-2014.

Cones: ps1util.mean_objects (objects with nDetections <= 8, each as one detection at its mean epoch),
along the path sampled every 2 d over the PS1 span, cells of 0.1 deg. A row is a candidate when it lies inside
the 4-sigma ellipse of the clone cloud (plus its error) at its own epoch. -> ps1_cat.json
"""
import json, math, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.time import Time
import ps1util as U                          # noqa: E402
import orbitlib as O                          # noqa: E402
import predict as P                           # noqa: E402

fit = sys.argv[1]
t = np.arange(55250.0, 56800.0, 2.0)          # MJD 2010-02 .. 2014-05
rows = P.run(fit, list(t + 2400000.5), "F51", nclone=200)
# only epochs when the field is at night-time elongation (> 60 deg): PS1 never pointed nearer the Sun
from astropy.coordinates import get_sun
sun = get_sun(Time(t, format="mjd"))
el = []
for r, s in zip(rows, sun):
    u1, u2 = O.unit(r["ra"], r["dec"]), O.unit(s.ra.deg, s.dec.deg)
    el.append(math.degrees(math.acos(float(u1 @ u2))))
pts = [(r["ra"], r["dec"]) for r, e in zip(rows, el) if e > 60]
cell = 0.1
cells = {}
for ra, dec in pts:
    key = (math.floor(ra * math.cos(math.radians(dec)) / cell), math.floor(dec / cell))
    cells.setdefault(key, []).append((ra, dec))
cones = []
for v in cells.values():
    v = np.array(v)
    ra0, dec0 = v[:, 0].mean(), v[:, 1].mean()
    rad = max(np.hypot((v[:, 0] - ra0) * math.cos(math.radians(dec0)), v[:, 1] - dec0).max(), 0) + 30 / 3600
    cones.append(dict(ra=float(ra0), dec=float(dec0), radius=float(rad)))
print(len(cones), "cones")


def one(c):
    for k in range(3):
        try:
            return U.mean_objects(c["ra"], c["dec"], c["radius"])
        except Exception as e:  # noqa
            print("retry", e)
    return []


allr = {}
with ThreadPoolExecutor(3) as ex:
    for got in ex.map(one, cones):
        for r in got:
            allr[r["id"]] = r
allr = list(allr.values())
print(len(allr), "rows")
json.dump(allr, open("ps1_rows.json", "w"))
