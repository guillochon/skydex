"""MPC sky-coverage pointing files (https://www.minorplanetcenter.net/iau/data/skycov.tgz): find every frame
whose footprint contains HSC 44261340, for the Siding Spring Survey (E12) and other observers, 2004-2013.
Each file skycov/<OBS>/<YEAR><DOY>.DAT has one frame per line: 4 corner RA/Dec pairs in radians, then an optional
limiting magnitude. Writes skycov_hits.csv."""
import tarfile, csv, math, re, datetime
from pathlib import Path
import numpy as np, requests
try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception: pass
HERE = Path(__file__).resolve().parent
TGZ = HERE / "skycov.tgz"
if not TGZ.exists():
    with requests.get("https://www.minorplanetcenter.net/iau/data/skycov.tgz", stream=True, timeout=600, headers={"User-Agent": "research-script"}) as r:
        r.raise_for_status()
        with open(TGZ, "wb") as f:
            for ch in r.iter_content(1 << 20): f.write(ch)
RA0, DEC0 = np.radians(169.553735), np.radians(-32.828286)
def tangent(ra, dec):  # gnomonic projection about the target
    c = np.sin(DEC0) * np.sin(dec) + np.cos(DEC0) * np.cos(dec) * np.cos(ra - RA0)
    x = np.cos(dec) * np.sin(ra - RA0) / c
    y = (np.cos(DEC0) * np.sin(dec) - np.sin(DEC0) * np.cos(dec) * np.cos(ra - RA0)) / c
    return x, y, c
def contains(cr):
    x, y, c = tangent(cr[:, 0], cr[:, 1])
    if np.any(c <= 0.2): return False
    s = [np.sign(x[i] * y[(i + 1) % 4] - x[(i + 1) % 4] * y[i]) for i in range(4)]  # origin vs each edge
    return all(v >= 0 for v in s) or all(v <= 0 for v in s)
hits, nfiles, nframes, seen = [], 0, {}, {}
with tarfile.open(TGZ, "r:gz") as tf:
    for m in tf:
        if not m.isfile(): continue
        mm = re.match(r"skycov/([^/]+)/(\d{4})(\d{3})\.DAT$", m.name)  # actual layout: skycov/<OBSERVER>/<YYYYDDD>.DAT
        if not mm: continue
        obs, yr, doy = mm.group(1), int(mm.group(2)), int(mm.group(3))
        seen[obs] = seen.get(obs, set()) | {yr}
        if not (2003 <= yr <= 2014): continue
        nfiles += 1
        for line in tf.extractfile(m).read().decode(errors="replace").splitlines():
            p = line.split()
            if len(p) < 8: continue
            try: v = [float(q) for q in p[:8]]
            except ValueError: continue
            nframes[obs] = nframes.get(obs, 0) + 1
            cr = np.array(v).reshape(4, 2)
            if abs(cr[:, 1].mean() - DEC0) > 0.2: continue
            if contains(cr):
                lim = p[8] if len(p) > 8 else ""
                dt = datetime.date(yr, 1, 1) + datetime.timedelta(doy - 1)
                hits.append(dict(observer=obs, year=yr, doy=doy, date=dt.isoformat(), limmag=lim,
                                 width_deg=round(math.degrees(abs(cr[0,0]-cr[1,0])*math.cos(DEC0)) or 0, 2), line=line.strip()))
print("files scanned 2003-2014:", nfiles)
print("observers and years in archive:", {k: (min(v), max(v)) for k, v in sorted(seen.items())})
print("frames scanned by observer:", nframes)
with open(HERE / "skycov_hits.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(hits[0]) if hits else ["observer"]); w.writeheader(); w.writerows(hits)
from collections import Counter
print("hits:", len(hits)); print(Counter((h["observer"], h["year"]) for h in hits))
