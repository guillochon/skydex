"""Fetch the DECam CCD holding the predicted position of 2017 HT119 for each listed exposure and keep a
600x600-pixel stamp plus the headers.

    python decam_fetch.py <fit.npz> <exposures.json> <cache_dir>
exposures.json: {utc_mid: {archive_filename, ...}} from noirlab_search.py (DECam instcal images).

The CCD is found with the NOIRLab Astro Data Archive SIA service (vohdu), matched on exposure time rather than file
name (SIA often lists only one processing version of an exposure, e.g. _ls11, not the _v1 file named by the archive
search), and retrieved as a single HDU. The Community Pipeline TPV WCS (read by astropy) says whether the prediction
falls on the CCD.
"""
import datetime, io, json, math, os, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orb

warnings.simplefilter("ignore")
SIA = "https://astroarchive.noirlab.edu/api/sia/vohdu"
RETRIEVE = "https://astroarchive.noirlab.edu/api/retrieve/{md5}/"
UA = {"User-Agent": "skydex-precovery"}
HALF = 300


def get(url, params=None, timeout=600, tries=3):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=timeout)
            if r.status_code in (401, 403, 404):
                return r
            r.raise_for_status()
            return r
        except requests.RequestException:
            if k == tries - 1:
                raise
            time.sleep(10 * (k + 1))


def predict(fit, times, stn="W84"):
    d = np.load(fit)
    t = Time(times, scale="utc")
    X = orb.propagate(d["state"][None, :], float(d["t0"]), t.tdb.jd)
    ra, dec, _ = orb.astrometric(X, orb.observer_bary(t, stn))
    return ra[:, 0], dec[:, 0]


def ccds_at(ra, dec, t_mid):
    """(md5, hdu, filename) of instcal CCDs near (ra, dec) for the exposure with mid-time t_mid, nearest first.
    The SIA url names the extension counted from 0 after the primary; FITS numbering is one more."""
    r = get(SIA, dict(POS=f"{ra:.5f},{dec:.5f}", SIZE="0.15", instrument="decam", proc_type="instcal",
                      prod_type="image", format="json"))
    tm = datetime.datetime.fromisoformat(t_mid)
    out = []
    for x in r.json()[1:]:
        try:
            tx = datetime.datetime.fromisoformat(x["file_dateobs"][:19])
        except (KeyError, ValueError):
            continue
        if abs((tx - tm).total_seconds()) > 3:
            continue
        md5 = x["url"].split("/retrieve/")[1].split("/")[0]
        hdu = int(x["url"].split("hdus=")[1].split(",")[1]) + 1
        sep = math.hypot((x["ra_center"] - ra) * math.cos(math.radians(dec)), x["dec_center"] - dec)
        out.append((sep, md5, hdu, x["archive_filename"].split("/")[-1]))
    return [o[1:] for o in sorted(out)[:3]]


def fetch_ccd(md5, hdu):
    r = get(RETRIEVE.format(md5=md5), dict(hdus=f"0,{hdu}"), timeout=900)
    if r.status_code in (401, 403) or not r.content.startswith(b"SIMPLE"):
        return None
    with fits.open(io.BytesIO(r.content)) as h:
        return h[0].header.copy(), h[1].header.copy(), np.asarray(h[1].data, np.float64)


def one(job):
    t, ra, dec, cache = job
    out = cache / (t.replace(":", "") + ".npz")
    if out.exists():
        return t, "cached"
    try:
        cands = ccds_at(ra, dec, t)
    except Exception as e:      # noqa: BLE001
        return t, f"ccd lookup failed: {e}"
    if not cands:
        return t, "no CCD in SIA within 0.15 deg"
    for md5, hdu, fname in cands:
        try:
            g = fetch_ccd(md5, hdu)
        except Exception as e:  # noqa: BLE001
            return t, f"fetch failed: {e}"
        if g is None:
            return t, "proprietary"
        h0, h1, img = g
        x, y = WCS(h1).all_world2pix(ra, dec, 0)
        ny, nx = img.shape
        if 0 <= x < nx and 0 <= y < ny:
            xi, yi = int(round(float(x))), int(round(float(y)))
            x0, y0 = max(0, xi - HALF), max(0, yi - HALF)
            st = img[y0:min(ny, yi + HALF), x0:min(nx, xi + HALF)]
            np.savez_compressed(out, img=st.astype(np.float32), x0=x0, y0=y0,
                                h0=h0.tostring(), h1=h1.tostring(), pred=np.array([ra, dec]), fname=fname, hdu=hdu)
            return t, f"ok hdu {hdu} x {float(x):.0f} y {float(y):.0f}"
    return t, "off chip"


def main():
    fit, exps, cache = sys.argv[1], json.load(open(sys.argv[2])), Path(sys.argv[3])
    cache.mkdir(parents=True, exist_ok=True)
    times = sorted(exps)
    ra, dec = predict(fit, times)
    jobs = [(t, float(a), float(d), cache) for t, a, d in zip(times, ra, dec)]
    with ThreadPoolExecutor(max_workers=4) as ex:
        for t, res in ex.map(one, jobs):
            print(t, exps[t]["archive_filename"].split("/")[-1], res, flush=True)


if __name__ == "__main__":
    main()
