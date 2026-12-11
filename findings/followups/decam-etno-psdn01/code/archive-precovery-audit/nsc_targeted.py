"""NSC DR2 catalog stage, targeted: p9watch's cones() steps 5 d along the path, which leaves gaps for a body moving
~70"/day, so cones are placed instead at the prediction for each DECam exposure (find_decam.py) and at 13 points of
the 2009-2018 path (coverage check).
    python nsc_targeted.py TRACK.npz EXPOSURES.json OUT.json
"""
import json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackeph as T
trk = T.Track(sys.argv[1]); T.patch_p9watch(trk.pv.shape[1])
from p9watch import precovery as P
exps = json.load(open(sys.argv[2]))
out = dict(exposures=[], coverage=[])
for e in exps:
    if e["mjd"] > 58850:
        continue
    rows = P.query_nsc(dict(ra=e["pred_ra"], dec=e["pred_dec"], radius=0.01))
    same = [r for r in rows if abs(r["mjd"] - e["mjd"]) < 0.01]
    near = sorted((math.hypot((r["ra"] - e["pred_ra"]) * math.cos(math.radians(e["pred_dec"])), r["dec"] - e["pred_dec"]) * 3600,
                   r["band"], r["mag"]) for r in same)
    out["exposures"].append(dict(file=e["file"], mjd=e["mjd"], in_nsc=len(same) > 0, nearest=near[:3]))
    print(e["file"], len(same), near[:2], flush=True)
for y in range(2010, 2019):
    jd, obs, pv, ra, dec, delta = trk.radec([f"{y}-02-01T06:00:00"], "W84")
    n = P.datalab_query(f"SELECT count(*) AS n FROM nsc_dr2.object AS o WHERE q3c_radial_query(o.ra, o.dec, {ra[0,0]:.5f}, {dec[0,0]:.5f}, 0.25)")
    out["coverage"].append(dict(date=f"{y}-02-01", ra=float(ra[0, 0]), dec=float(dec[0, 0]), nsc_objects_r15arcmin=int(n[0]["n"])))
    print(out["coverage"][-1], flush=True)
Path(sys.argv[3]).write_text(json.dumps(out, indent=1))
