"""Download the single CCD containing HSC 44261340 from each DECam instcal exposure (image + dqmask + wtmap),
using the NOIRLab retrieve API's hdus= option. Reads ccd_hits.csv and decam_files.csv; writes ccd/<file>."""
import os, requests, pandas as pd, concurrent.futures as cf
try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception: pass
h = pd.read_csv("ccd_hits.csv")
f = pd.read_csv("decam_files.csv").drop_duplicates("md5sum")
f = f[f.proc_type == "instcal"]
f["stem"] = f.archive_filename.str.extract(r"(c4d_\d{6}_\d{6})")[0]
img = f.set_index("md5sum")
os.makedirs("ccd", exist_ok=True)
jobs = []
for r in h.itertuples():
    stem = img.loc[r.md5sum, "stem"]
    for prod in ("image", "dqmask", "wtmap"):
        m = f[(f.stem == stem) & (f.prod_type == prod)]
        if prod == "image": m = m[m.md5sum == r.md5sum]
        if len(m): jobs.append((m.md5sum.iloc[0], r.hdu, f"ccd/{os.path.basename(m.archive_filename.iloc[0]).replace('.fits.fz', '')}_{r.ccd}.fits"))
def get(j):
    md5, hdu, fn = j
    if os.path.exists(fn): return fn, "exists"
    r = requests.get(f"https://astroarchive.noirlab.edu/api/retrieve/{md5}/", params={"hdus": f"0,{hdu}"}, timeout=900)
    if r.status_code != 200: return fn, f"HTTP {r.status_code}"
    open(fn + ".part", "wb").write(r.content); os.replace(fn + ".part", fn); return fn, f"{len(r.content)/1e6:.1f} MB"
print(len(jobs), "files")
with cf.ThreadPoolExecutor(6) as ex:
    res = list(ex.map(get, jobs))
bad = [x for x in res if x[1].startswith("HTTP")]
print("failed:", len(bad), bad[:5])
