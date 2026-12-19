"""For every public DECam instcal image near HSC 44261340 (from decam_files.csv), read its headers from the
NOIRLab header API and find the CCD extension containing the star. Writes ccd_hits.csv."""
import json, os, warnings, requests, numpy as np, pandas as pd, concurrent.futures as cf
from astropy.io.fits import Header
from astropy.wcs import WCS
warnings.filterwarnings("ignore")
try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception: pass
RA, DEC = 169.553735, -32.828286
d = pd.read_csv("decam_files.csv").drop_duplicates("md5sum")
d = d[d.instrument.str.contains("decam", case=False, na=False) & (d.proc_type == "instcal") & (d.prod_type == "image")]
os.makedirs("hdrs", exist_ok=True)
def one(row):
    fn = f"hdrs/{row.md5sum}.json"
    if not os.path.exists(fn):
        r = requests.get(f"https://astroarchive.noirlab.edu/api/header/{row.md5sum}/?format=json", timeout=300)
        if r.status_code != 200: return row.md5sum, f"HTTP {r.status_code}: {r.text[:100]}"
        open(fn, "w", encoding="utf-8").write(r.text)
    hs = json.load(open(fn, encoding="utf-8")); out = []
    for i, h in enumerate(hs):
        if not h or "CRVAL1" not in h: continue
        H = Header()
        for k, v in h.items():
            if k in ("COMMENT", "HISTORY", "") or isinstance(v, (list, dict)): continue
            try: H[k] = v
            except Exception: pass
        try:
            w = WCS(H); x, y = w.all_world2pix(RA, DEC, 0)
        except Exception as e: continue
        nx, ny = h.get("NAXIS1", 2046), h.get("NAXIS2", 4094)
        if 0 <= x < nx and 0 <= y < ny:
            out.append(dict(md5sum=row.md5sum, caldat=row.caldat, filt=row.ifilter.split()[0], exposure=row.exposure, proposal=row.proposal,
                            hdu=i, ccd=h.get("EXTNAME"), x=float(x), y=float(y), edge=float(min(x, y, nx-1-x, ny-1-y)),
                            fwhm=h.get("FWHM"), magzero=h.get("MAGZERO") or h.get("MAGZPT"), seeing=h.get("SEEING"), mjd=h.get("MJD-OBS")))
    return row.md5sum, out
hits, miss, err = [], [], {}
with cf.ThreadPoolExecutor(6) as ex:
    for m, o in ex.map(one, d.itertuples()):
        if isinstance(o, str): err[m] = o
        elif o: hits.extend(o)
        else: miss.append(m)
print("header errors:", len(err)); [print("  ", d.set_index("md5sum").loc[m, ["caldat", "ifilter", "release_date"]].tolist(), e) for m, e in list(err.items())[:10]]
h = pd.DataFrame(hits).sort_values(["caldat", "filt"]); h.to_csv("ccd_hits.csv", index=False)
print("exposures:", len(d), "with the star on a CCD:", h.md5sum.nunique(), "missing (gap/off):", len(miss))
print(h.groupby(["caldat", "filt"]).agg(n=("md5sum", "size"), texp=("exposure", "sum"), edge=("edge", "min")).to_string())
