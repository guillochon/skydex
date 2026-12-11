"""NOIRLab Source Catalog DR2 along PSDN01's path.

1. For each DECam exposure up to 2019-12 (find_decam.py), NSC measurements from that exposure within 36" of the
   prediction at its own time. A body moving ~70"/day leaves gaps between cones spaced in days along the path, so
   each cone is centred on one exposure's prediction.
2. Coverage of the 2010-2018 path: for one point per year (1 February), the number of NSC objects within 15', the
   nights of NSC measurements within 3', and how far PSDN01 was from that point on each of those nights.

    python nsc_targeted.py TRACK.npz EXPOSURES.json OUT.json
"""
import json, math, sys
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive as A
import trackeph as T


def cone_sql(ra, dec, r):
    return ("SELECT m.mjd, m.ra, m.dec, m.filter, m.mag_auto FROM nsc_dr2.object AS o JOIN nsc_dr2.meas AS m "
            f"ON m.objectid = o.id WHERE q3c_radial_query(o.ra, o.dec, {ra:.6f}, {dec:.6f}, {r:.5f})")


trk = T.Track(sys.argv[1])
exps = json.load(open(sys.argv[2]))
out = dict(exposures=[], coverage=[])
for e in exps:
    if e["mjd"] > 58850:
        continue
    rows = A.datalab(cone_sql(e["pred_ra"], e["pred_dec"], 0.01))
    same = [r for r in rows if abs(float(r["mjd"]) - e["mjd"]) < 0.01]
    near = sorted((math.hypot((float(r["ra"]) - e["pred_ra"]) * math.cos(math.radians(e["pred_dec"])),
                              float(r["dec"]) - e["pred_dec"]) * 3600, r["filter"].strip(), float(r["mag_auto"])) for r in same)
    out["exposures"].append(dict(file=e["file"], mjd=e["mjd"], in_nsc=len(same) > 0, nearest=near[:3]))
    print(e["file"], len(same), near[:2], flush=True)
for y in range(2010, 2019):
    _, _, _, ra, dec, _ = trk.radec([f"{y}-02-01T06:00:00"], "500")
    ra0, de0 = float(ra[0, 0]), float(dec[0, 0])
    n = A.datalab(f"SELECT count(*) AS n FROM nsc_dr2.object AS o WHERE q3c_radial_query(o.ra, o.dec, {ra0:.5f}, {de0:.5f}, 0.25)")
    nights = sorted({round(float(r["mjd"]), 2) for r in A.datalab(cone_sql(ra0, de0, 0.05))})
    dist = []
    for m in nights:
        _, _, _, pra, pde, _ = trk.radec([Time(m, format="mjd").isot], "500")
        dist.append(float(np.hypot((pra[0, 0] - ra0) * math.cos(math.radians(de0)), pde[0, 0] - de0)))
    out["coverage"].append(dict(date=f"{y}-02-01", ra=ra0, dec=de0, nsc_objects_r15arcmin=int(n[0]["n"]),
                                nsc_nights_r3arcmin=[Time(m, format="mjd").isot[:10] for m in nights],
                                body_distance_deg=[round(d, 2) for d in dist],
                                min_body_distance_deg=round(min(dist), 2) if dist else None))
    print(out["coverage"][-1], flush=True)
Path(sys.argv[3]).write_text(json.dumps(out, indent=1))
