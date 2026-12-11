"""Candidates among PS1 rows: inside the 4-sigma clone ellipse (plus row error) at the row's epoch, F51 site.
(No stationary test is needed: no row falls inside the ellipse.)"""
import json, math, sys
import numpy as np
from astropy.time import Time
import orbitlib as O
import predict as P

fit = sys.argv[1]
rows = json.load(open("ps1_rows.json"))
mjd = np.array([r["mjd"] for r in rows])
ra = np.array([r["ra"] for r in rows]); dec = np.array([r["dec"] for r in rows])
# nominal position at each distinct epoch (rows of one object repeat per band)
um, inv = np.unique(np.round(mjd, 4), return_inverse=True)
pr = P.run(fit, list(um + 2400000.5), "F51", nclone=200)
out = []
for k, r in enumerate(rows):
    p = pr[inv[k]]
    de, dn = O.tangent_offsets(r["ra"], r["dec"], p["ra"], p["dec"])
    pa = math.radians(p["pa"])
    along = de * math.sin(pa) + dn * math.cos(pa); across = de * math.cos(pa) - dn * math.sin(pa)
    e = max(r["err"], 0.1)
    z = math.hypot(along / math.hypot(p["smaj"], e), across / math.hypot(p["smin"], e))
    if z < float(sys.argv[2] if len(sys.argv) > 2 else 4):
        out.append(dict(r, date=Time(r["mjd"], format="mjd").iso[:16], along=float(along), across=float(across), z=z,
                        smaj=p["smaj"], V=p["V"]))
out.sort(key=lambda x: x["mjd"])
for x in out:
    print(f"{x['date']} {x['band']} mag {x['mag']:.2f}+-{x['magerr']:.2f} V_pred {x['V']:.2f} along {x['along']:+.2f} "
          f"across {x['across']:+.2f} (1sig {x['smaj']:.2f}) z {x['z']:.2f} err {x['err']:.2f} obj {x['obj']}")
json.dump(out, open("ps1_cands.json", "w"), indent=1)
