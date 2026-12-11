"""NSC DR2 catalogue matches of GCT0098 on the exposures that contain its predicted position.

    python nsc_match.py nsc_cover.csv out.json [radius_arcsec]

One NSC DR2 cone per exposure around the N-body prediction (Data Lab Query Manager, anonymous; archive_util.nsc_cone),
keeps the measurements taken on that exposure (|mjd - start| < 0.002 d) and flags stationary sources: other
detections within max(1", 2 x error) on >= 2 other nights.
Also counts same-exposure sources in the cone for the chance-match rate.
"""
import json
import math
import sys

import numpy as np
from scipy.spatial import cKDTree

import pandas as pd

import archive_util as AU


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def stationary(rows, i, tree, mjd, r_arcsec=1.0):
    """Other detections within max(r, 2 x error) on at least two other nights: a fixed source."""
    nb = tree.query_ball_point(unit(rows[i]["ra"], rows[i]["dec"]), math.radians(max(r_arcsec, 2 * rows[i]["err"]) / 3600))
    return len({math.floor(mjd[j]) for j in nb if abs(mjd[j] - rows[i]["mjd"]) > 0.5}) >= 2


def query_nsc(c):
    out = []
    for r in AU.nsc_cone(c["ra"], c["dec"], c["radius"]):
        try:
            mag = float(r["mag_auto"])
        except ValueError:
            continue
        if not 5 < mag < 30:
            continue
        out.append(dict(id=r["measid"], obj=r["objectid"], exposure=r["exposure"], mjd=float(r["mjd"]), ra=float(r["ra"]),
                        dec=float(r["dec"]), err=max(float(r["raerr"] or 0.1), float(r["decerr"] or 0.1), 0.05),
                        band=r["filter"].strip(), mag=mag, magerr=float(r["magerr_auto"] or 0.1)))
    return out


cov = pd.read_csv(sys.argv[1])
rad = float(sys.argv[3]) if len(sys.argv) > 3 else 30.0
out = []
for _, e in cov.iterrows():
    c = dict(ra=e.pred_ra, dec=e.pred_dec, radius=rad / 3600)
    rows = query_nsc(c)
    mjd = np.array([r["mjd"] for r in rows])
    tree = cKDTree(unit(np.array([r["ra"] for r in rows]), np.array([r["dec"] for r in rows])))
    start = e.mjd
    same = [i for i in range(len(rows)) if abs(rows[i]["mjd"] - start) < 0.002]
    cands = []
    for i in same:
        r = rows[i]
        dx = ((r["ra"] - e.pred_ra + 180) % 360 - 180) * math.cos(math.radians(e.pred_dec)) * 3600
        dy = (r["dec"] - e.pred_dec) * 3600
        cands.append(dict(r, dx=dx, dy=dy, sep=math.hypot(dx, dy), stationary=stationary(rows, i, tree, mjd)))
    cands.sort(key=lambda x: x["sep"])
    out.append(dict(exposure=e.exposure, mid_mjd=e.mid, start_mjd=start, filter=e["filter"], exptime=e.exptime,
                    depth95=e.depth95, V_pred=e.V, r99=e.r99, pred_ra=e.pred_ra, pred_dec=e.pred_dec,
                    n_rows_cone=len(rows), n_same_exposure=len(same), density_per_arcsec2=len(same) / (math.pi * rad ** 2),
                    nearest=cands[:5]))
    b = cands[0] if cands else None
    print(e.exposure, e["filter"], f"V {e.V:.2f}", f"same-exp {len(same)}",
          f"nearest {b['sep']:.2f}\" mag {b['mag']:.2f} stat {b['stationary']}" if b else "none", flush=True)
json.dump(out, open(sys.argv[2], "w"), indent=1)
