"""Independent centroids (measure_decam.py) of the 12 skydex DECam detections minus the skydex ADES positions.
    python compare_astrometry.py ADES.psv MEAS.json OUT.json"""
import json, math, statistics, sys
a = {}
for l in open(sys.argv[1]):
    p = l.split("|")
    if len(p) > 5 and p[1].startswith("W84_"):
        a[p[1].split("_")[1]] = (float(p[5]), float(p[6]))
rows = []
for r in json.load(open(sys.argv[2])):
    if r.get("known") and r.get("ra") is not None:
        ra, de = a[r["expnum"]]
        dx, dy = (r["ra"] - ra) * math.cos(math.radians(de)) * 3600, (r["dec"] - de) * 3600
        rows.append(dict(expnum=r["expnum"], dra=dx, ddec=dy, sep=math.hypot(dx, dy), err=r["err_ra"]))
s = [x["sep"] for x in rows]
out = dict(n=len(rows), median_sep=statistics.median(s), max_sep=max(s), rows=rows)
json.dump(out, open(sys.argv[3], "w"), indent=1)
print({k: v for k, v in out.items() if k != "rows"})
