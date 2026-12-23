"""Static-sky map for each measured frame: Legacy Surveys DR10 r (or g) coadd around the prediction, as PSF-weighted flux [nMgy] on
the grid of maps.py.   python static.py MAPDIR meas_*.json"""
import io, json, os, sys, time, requests, concurrent.futures as cf
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates
import measure as M
D = sys.argv[1]
def job(r):
    p = f"{D}/static_{r['name']}.npz"
    if os.path.exists(p): return 1
    ra, dec = round(r["ra"] / .004) * .004, round(r["dec"] / .004) * .004      # one cutout serves all frames of a night
    c = f"{D}/ls_{ra:.3f}_{dec:.3f}.fits"
    for k in range(6):
        if os.path.exists(c): break
        try:
            q = requests.get("https://www.legacysurvey.org/viewer/fits-cutout", params=dict(ra=f"{ra:.4f}", dec=f"{dec:.4f}", layer="ls-dr10", pixscale=0.262, size=400, bands="r"), timeout=60, headers={"User-Agent": "precovery-script"})
            q.raise_for_status(); open(c, "wb").write(q.content); time.sleep(1.5)
        except Exception as e: err = e; time.sleep(6 * k + 5)
    else:
        if not os.path.exists(c): print(r["name"], repr(err)[:120], flush=True); return 0
    f = fits.open(c)
    d = np.squeeze(f[0].data).astype(float); w = WCS(f[0].header).celestial
    s = 1.2 / 2.355 / 0.262                                    # matched filter for a 1.2" seeing coadd: PSF flux of a point source
    F = gaussian_filter(d, s, truncate=5) * 4 * np.pi * s ** 2
    A, B, _, _ = M.grid(r["ra"], r["dec"], 40.0, 0.2); x, y = w.all_world2pix(A.ravel(), B.ravel(), 0)
    g = map_coordinates(F, [y, x], order=1, cval=np.nan).reshape(A.shape)
    np.savez_compressed(p, s=g.astype("f4"), sd=np.float32(np.percentile(g, 50) - np.percentile(g, 15.87))); return 1
R = [r for f in sys.argv[2:] for r in json.load(open(f)) if "err" not in r]
print(sum(map(job, R)), "of", len(R))
