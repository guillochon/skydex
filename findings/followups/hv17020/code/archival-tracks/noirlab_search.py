"""Every instcal or raw image in the NOIRLab archive whose field holds the prediction (public or not).
    python noirlab_search.py refit.json track.csv noirlab.csv"""
import csv, json, sys, time, concurrent.futures as cf, requests
import numpy as np
from astropy.time import Time
URL = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=50000"
tr = list(csv.DictReader(open(sys.argv[2])))
m, ra, dec, el = (np.array([float(x[k]) for x in tr]) for k in ("mjd", "ra", "dec", "elong"))
def job(a):
    k, ptype = a
    b = np.where((m >= m[0] + k * 90 - 10) & (m < m[0] + (k + 1) * 90 + 10))[0]
    if not len(b) or el[b].max() < 40: return []
    c = np.mean(((ra[b] + 180) % 360)) - 180
    d = ((ra[b] - c + 180) % 360) - 180
    lo, hi = c + d.min() - 1.3, c + d.max() + 1.3
    boxes = [(lo % 360, hi % 360)] if (lo % 360) < (hi % 360) else [(lo % 360, 360), (0, hi % 360)]
    out = []
    for r in boxes:
        body = dict(outfields=["md5sum", "archive_filename", "ra_center", "dec_center", "dateobs_center", "exposure", "ifilter", "release_date", "proposal", "proc_type", "instrument", "seeing", "depth"],
            search=[["proc_type", ptype], ["caldat", Time(m[0] + k * 90, format="mjd").isot[:10], Time(m[0] + (k + 1) * 90, format="mjd").isot[:10]],
                    ["ra_center", float(r[0]), float(r[1])], ["dec_center", float(dec[b].min() - 1.3), float(dec[b].max() + 1.3)]])
        for q in range(4):
            try:
                j = requests.post(URL, json=body, timeout=200, headers={"User-Agent": "precovery-script"}); j.raise_for_status(); out += j.json()[1:]; break
            except Exception as e:
                err = str(e)[:150] + " " + (j.text[:200] if "j" in dir() else ""); time.sleep(4)
        else: print("FAILED", k, ptype, err, flush=True)
    return out
n = int((m[-1] - m[0]) / 90) + 1
rows = []
with cf.ThreadPoolExecutor(6) as ex:
    for o in ex.map(job, [(k, p) for k in range(n) for p in ("instcal", "raw")]): rows += o
print(len(rows), "rows")
seen, L = set(), []
for x in rows:
    if x["md5sum"] in seen or not x["dateobs_center"]: continue
    seen.add(x["md5sum"]); L.append(x)
t = Time([x["dateobs_center"].replace("Z", "").replace("+00:00", "")[:23] for x in L], scale="utc")
R = np.degrees(np.interp(t.mjd, m, np.unwrap(np.radians(ra)))) % 360; D = np.interp(t.mjd, m, dec)
sep = np.hypot(((R - [x["ra_center"] for x in L] + 180) % 360 - 180) * np.cos(np.radians(D)), D - np.array([x["dec_center"] for x in L]))
keep = [k for k in np.argsort(t.mjd) if sep[k] < 1.15]
with open(sys.argv[3], "w", newline="") as f:
    w = csv.writer(f); w.writerow("date mjd instrument proc filter exp sep_deg pred_ra pred_dec release proposal seeing depth md5 file".split())
    for k in keep:
        x = L[k]
        w.writerow([t[k].isot[:19], f"{t[k].mjd:.5f}", x["instrument"], x["proc_type"], (x["ifilter"] or "?").split(" ")[0], x["exposure"], f"{sep[k]:.3f}", f"{R[k]:.5f}", f"{D[k]:.5f}", str(x["release_date"])[:10], x["proposal"], x.get("seeing"), x.get("depth"), x["md5sum"], x["archive_filename"].split("/")[-1]])
print(len(keep), "in field")
