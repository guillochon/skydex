"""Public DECam InstCal exposures whose field holds GCT0098's predicted position: a NOIRLab Astro Data Archive
advanced search per 120-day window around the predicted path, then the prediction at each exposure's own time.

    python decam_find.py fit.json START END out.csv
Prediction: N-body clones of fit.json at W84. Field radius 1.1 deg. Only exposures released by today.
"""
import calendar
import csv
import json
import sys
import time

import numpy as np
from astropy.time import Time

import archive_util as AU  # noqa: E402

import predict as P  # noqa: E402



def day(mjd):
    return Time(mjd, format="mjd").isot[:10]


fit = json.load(open(sys.argv[1]))
t_lo, t_hi = Time(sys.argv[2]).mjd, Time(sys.argv[3]).mjd
today = time.strftime("%Y-%m-%d")
found = {}
for lo in np.arange(t_lo, t_hi, 120.0):
    hi = lo + 120.0
    g = Time(np.arange(lo, hi + 5, 5.0), format="mjd", scale="utc")
    ra, de, r, delta, ph, el, V = P.clone_track(fit, g, n=20)
    ra, de, el = ra[:, 0], de[:, 0], el
    if el.max() < 60:          # never in the night sky in this window
        continue
    ra_c = float(np.degrees(np.arctan2(np.sin(np.radians(ra)).mean(), np.cos(np.radians(ra)).mean())) % 360)
    dra = (ra - ra_c + 180) % 360 - 180
    pad = 1.2 / np.cos(np.radians(abs(de).max() + 1.2))
    body = dict(outfields=["md5sum", "archive_filename", "ra_center", "dec_center", "dateobs_center", "exposure",
                           "ifilter", "release_date", "proposal", "proc_type"],
                search=[["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"],
                        ["caldat", day(lo - 1), day(hi + 1)], ["ra_center", ra_c + dra.min() - pad, ra_c + dra.max() + pad],
                        ["dec_center", float(de.min()) - 1.2, float(de.max()) + 1.2]])
    rows = AU.post_json(AU.ADV, body)[1:]
    print(day(lo), day(hi), len(rows), "archive rows", flush=True)
    for x in rows:
        try:
            tt = x["dateobs_center"].replace("Z", "")[:19]
            m = calendar.timegm(time.strptime(tt, "%Y-%m-%dT%H:%M:%S")) / 86400 + 40587
        except (KeyError, ValueError, AttributeError):
            continue
        if not lo - 1 <= m < hi + 1:
            continue
        key = x["archive_filename"].split("/")[-1][:20]
        found.setdefault(key, dict(x, mjd_mid=m))
    time.sleep(1)
L = list(found.values())
t = Time([x["mjd_mid"] for x in L], format="mjd", scale="utc")
ra, de, r, delta, ph, el, V = P.clone_track(fit, t, n=100, stn="W84")
r99, sx, sy = P.extent99(ra, de)
rows = []
for k, x in enumerate(L):
    c = np.sin(np.radians(de[k, 0])) * np.sin(np.radians(x["dec_center"])) + np.cos(np.radians(de[k, 0])) * \
        np.cos(np.radians(x["dec_center"])) * np.cos(np.radians(ra[k, 0] - x["ra_center"]))
    sep = float(np.degrees(np.arccos(np.clip(c, -1, 1))))
    if sep < 1.1:
        rows.append(dict(file=x["archive_filename"].split("/")[-1], md5=x["md5sum"], mjd_mid=f"{x['mjd_mid']:.5f}",
                         date=t[k].isot[:19], band=(x.get("ifilter") or "?")[:1], exptime=x.get("exposure"),
                         release=str(x.get("release_date"))[:10], proposal=x.get("proposal"),
                         public=str(x.get("release_date"))[:10] <= today, sep_deg=f"{sep:.3f}",
                         pred_ra=f"{ra[k, 0]:.6f}", pred_dec=f"{de[k, 0]:.6f}", V=f"{V[k]:.2f}", r99=f"{r99[k]:.2f}"))
rows.sort(key=lambda r: r["mjd_mid"])
with open(sys.argv[4], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r["date"], r["band"], r["exptime"], r["public"], r["proposal"], r["sep_deg"], r["V"], r["file"])
