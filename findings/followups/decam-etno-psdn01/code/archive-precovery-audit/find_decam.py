"""List public DECam InstCal exposures whose field holds PSDN01's predicted position at the exposure's own time.

The path from MJD_LO to MJD_HI is cut into 120-day windows. For each window the NOIRLab advanced search returns the
DECam InstCal images whose pointing lies in the window's RA/Dec range padded by the DECam field radius (1.15 deg).
An exposure is kept when its band is g, r, i or z, it lasts >= 30 s, it is public, and the geocentric prediction at
its mid-time lies within 1.15 deg of its pointing. Reprocessed copies of one exposure are merged (the original
Community Pipeline file, name with "_v", preferred).

    python find_decam.py TRACK.npz OUT.json [MJD_LO] [MJD_HI]
"""
import json, math, sys, time
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive as A
import trackeph as T

FIELD_R, WINDOW, BANDS = 1.15, 120.0, "griz"
trk = T.Track(sys.argv[1])
lo = float(sys.argv[3]) if len(sys.argv) > 3 else 56170.0
hi = float(sys.argv[4]) if len(sys.argv) > 4 else 61384.0
today = time.strftime("%Y-%m-%d")


def day(mjd):
    return Time(mjd, format="mjd").isot[:10]


cands, nq = [], 0
for w0 in np.arange(lo, hi, WINDOW):
    g = np.arange(w0, w0 + WINDOW + 5, 5.0)
    _, _, _, ra, dec, _ = trk.radec(list(Time(g, format="mjd", scale="utc").isot), "500")
    ra, dec = ra[:, 0], dec[:, 0]
    pad = FIELD_R / math.cos(math.radians(float(np.abs(dec).max()) + FIELD_R))
    rows = A.decam_search(day(w0 - 1), day(w0 + WINDOW + 1), float(ra.min()) - pad, float(ra.max()) + pad,
                          float(dec.min()) - FIELD_R, float(dec.max()) + FIELD_R)
    nq += 1
    for r in rows:
        b = (r.get("ifilter") or "?")[0]
        if b not in BANDS or (r.get("exposure") or 0) < 30 or (r.get("release_date") or "9999") > today:
            continue
        m = Time(r["dateobs_center"].replace("Z", "")[:23], scale="utc").mjd
        if w0 <= m < w0 + WINDOW:
            cands.append(dict(md5=r["md5sum"], mjd=float(m), band=b, exptime=r["exposure"], ra=r["ra_center"],
                              dec=r["dec_center"], file=r["archive_filename"].split("/")[-1]))
print(f"{len(cands)} candidate exposures from {nq} searches", flush=True)
keep = []
if cands:
    ells = trk.ellipse(list(Time([c["mjd"] for c in cands], format="mjd", scale="utc").isot), "500")
    for c, e in zip(cands, ells):
        sep = math.degrees(math.acos(min(1.0, math.sin(math.radians(e["dec"])) * math.sin(math.radians(c["dec"])) +
                                         math.cos(math.radians(e["dec"])) * math.cos(math.radians(c["dec"])) *
                                         math.cos(math.radians(e["ra"] - c["ra"])))))
        if sep < FIELD_R:
            keep.append(dict(c, pred_ra=e["ra"], pred_dec=e["dec"], sigma_major=e["a"], V_pred=e["V"]))
best = {}
for c in sorted(keep, key=lambda c: ("_v" not in c["file"], c["file"])):
    best.setdefault((round(c["mjd"] * 86400), c["band"]), c)
out = sorted(best.values(), key=lambda c: c["mjd"])
Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
for e in out:
    print(f"{e['mjd']:.4f} {e['band']} {e['exptime']:6.1f}s {e['file']}  sig {e['sigma_major']:.2f}\" V {e['V_pred']:.2f}")
