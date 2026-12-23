"""DECam InstCal exposures (>= 60 s, g r i z VR N540 N708) whose CCDs hold the prediction, from the archive header service.
    python decam_find.py refit.json noirlab.csv decam_ccds.csv"""
import csv, json, sys, warnings, time, concurrent.futures as cf
import numpy as np, requests
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import track as T
warnings.simplefilter("ignore")
fit = json.load(open(sys.argv[1])); S = {}
for r in csv.DictReader(open(sys.argv[2])):
    if r["instrument"] == "decam" and r["proc"] == "instcal" and "_ooi_" in r["file"] and float(r["exp"]) >= 60 and r["filter"] in ("g", "r", "i", "z", "VR", "N540", "N708") and r["release"] <= "2026-12-22":
        S.setdefault(r["file"].split("_ooi")[0], []).append(r)
S = [sorted(v, key=lambda r: r["file"])[-1] for v in S.values()]     # latest reduction
mid = np.array([float(r["mjd"]) for r in S])
eph = T.ephem(fit, Time(mid, format="mjd", scale="utc"), "W84")
def job(a):
    r, ra, dec = a
    for q in range(4):
        try: j = requests.get(f"https://astroarchive.noirlab.edu/api/header/{r['md5']}/?format=json", timeout=100, headers={"User-Agent": "precovery-script"}).json(); break
        except Exception: time.sleep(3)
    else: return dict(r, status="header failed")
    best = None
    for k, x in enumerate(j[1:], 1):
        if "CRVAL1" not in x: continue
        if abs(x["CRVAL2"] - dec) > 3: continue
        h = fits.Header()
        for a_, v in x.items():
            if a_.startswith(("CTYPE", "CRVAL", "CRPIX", "CD1", "CD2", "PV", "CUNIT", "NAXIS1", "NAXIS2")): h[a_] = v
        w = WCS(h); px, py = w.wcs_world2pix(ra, dec, 0)
        if abs(px - 1023) > 1600 or abs(py - 2047) > 2700: continue
        px, py = w.all_world2pix(ra, dec, 0, quiet=True)
        m = float(min(px, py, 2045 - px, 4093 - py))
        if best is None or m > best[0]: best = (m, k, x.get("DETPOS"), float(px), float(py), x.get("FWHM"), x.get("AVSKY"))
    h0 = j[0]
    o = dict(date=h0["DATE-OBS"], exptime=h0["EXPTIME"], filter=r["filter"], proposal=r["proposal"], release=r["release"], seeing=h0.get("SEEING") or h0.get("FWHM"), magzero=h0.get("MAGZERO"), depth=h0.get("PHOTDPTH"), pred_ra=ra, pred_dec=dec, md5=r["md5"], file=r["file"])
    o["status"] = "off CCD"
    if best: o.update(hdu=best[1], detpos=best[2], x=best[3], y=best[4], margin_px=best[0], fwhm_px=best[5], sky=best[6], status="on CCD" if best[0] > 15 else "off CCD")
    return o
with cf.ThreadPoolExecutor(6) as ex: out = list(ex.map(job, zip(S, eph[0], eph[1])))
k = "date filter exptime status detpos hdu x y margin_px seeing fwhm_px sky magzero depth pred_ra pred_dec proposal release md5 file".split()
with open(sys.argv[3], "w", newline="") as f: w = csv.DictWriter(f, k, extrasaction="ignore"); w.writeheader(); w.writerows(sorted(out, key=lambda r: r["date"]))
for r in sorted(out, key=lambda r: r["date"]): print(r["date"][:19], r["filter"], r["exptime"], r["status"], r.get("detpos"), r.get("margin_px") and round(r["margin_px"]), "see", r.get("seeing"), "zp", r.get("magzero"), "dep", r.get("depth"), r.get("proposal"))
