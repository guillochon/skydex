"""Which pre-2001 HST exposures (ESA eHST ObsCore, within 6' of the star) have a footprint containing HSC 44261340?
Reads ehst_pre2001_6arcmin.ecsv; prints visits that contain the star and the distance of the star inside each footprint."""
import re, numpy as np
from astropy.table import Table
from astropy.time import Time
RA, DEC = 169.553735, -32.828286
t = Table.read("ehst_pre2001_6arcmin.ecsv")
def xy(p): p = np.array(p).reshape(-1, 2); return (p[:, 0]-RA)*np.cos(np.radians(DEC))*3600, (p[:, 1]-DEC)*3600
def inside_margin(poly):
    x, y = xy(poly); n = len(x); c = False; dmin = 1e9
    for i in range(n):
        j = (i+1) % n
        if (y[i] > 0) != (y[j] > 0) and 0 < (x[j]-x[i])*(0-y[i])/(y[j]-y[i]) + x[i]: c = not c
        ex, ey = x[j]-x[i], y[j]-y[i]; s = np.clip(-(x[i]*ex + y[i]*ey)/(ex*ex + ey*ey), 0, 1)
        dmin = min(dmin, np.hypot(x[i]+s*ex, y[i]+s*ey))
    return c, dmin
rows = {}
for r in t:
    polys = re.findall(r"polygon\s+(?:icrs\s+)?([-\d.eE\s]+)", str(r["s_region"]), flags=re.I)
    for p in polys:
        v = [float(q) for q in p.split()]
        if len(v) < 6: continue
        c, d = inside_margin(v)
        if c:
            day = Time(r["t_min"], format="mjd").iso[:10]
            f = re.search(r"f\d{3,4}[wnmlp]+", str(r["obs_id"]).lower())
            k = (day, str(r["instrument_name"]), f.group(0) if f else f'{float(r["em_min"])*1e9:.0f}-{float(r["em_max"])*1e9:.0f}nm')
            rows.setdefault(k, []).append((str(r["obs_id"]), round(d, 1), round(float(r["t_exptime"] or 0))))
for k in sorted(rows):
    v = rows[k]; print(k, "n=%d" % len(v), "edge-dist(\")=%.1f" % max(x[1] for x in v), [x[0] for x in v][:3])

# closest approach of each pre-2001 visit's footprints that do NOT contain the star
best = {}
for r in t:
    day = Time(r["t_min"], format="mjd").iso[:10]
    if day >= "2001-04-01": continue
    for p in re.findall(r"polygon\s+(?:icrs\s+)?([-\d.eE\s]+)", str(r["s_region"]), flags=re.I):
        v = [float(q) for q in p.split()]
        if len(v) < 6: continue
        c, d = inside_margin(v)
        k = (day, str(r["instrument_name"]).split("/")[0], str(r["obs_id"])[:14])
        if not c: best[k] = min(best.get(k, 1e9), d)
print("\nnearest footprint edge to the star, pre-2001-04 visits:")
for k in sorted(best): print(k, "%.0f\"" % best[k])
