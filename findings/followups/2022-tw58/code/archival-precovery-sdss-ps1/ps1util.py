"""Small helpers for the Pan-STARRS1 image and catalog services at STScI (requests + astropy only)."""
import csv, hashlib, io, math, os, time, warnings
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
FILES_URL = "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py"
CUT_URL = "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi"
MEAN_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ps1cache")
os.makedirs(CACHE, exist_ok=True)
PIX = 0.25   # arcsec per warp/stack pixel


def get(url, params, timeout=300, tries=4):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r.content
            if 400 <= r.status_code < 500:
                raise FileNotFoundError(f"HTTP {r.status_code}")
        except requests.RequestException:
            pass
        time.sleep(10 * (k + 1))
    raise RuntimeError(f"{url} failed after {tries} tries")


def files(ra, dec, kind, filters):
    """Images of a given type ('warp', 'stack') covering (ra, dec): list of dicts from ps1filenames.py."""
    txt = get(FILES_URL, dict(ra=f"{ra:.6f}", dec=f"{dec:.6f}", type=kind, filters=filters)).decode()
    lines = [ln.split() for ln in txt.splitlines() if ln.strip()]
    return [dict(zip(lines[0], ln)) for ln in lines[1:]]


def exposure(f):
    """Exposure id of a warp (the same exposure has one warp per sky cell)."""
    return f["filename"].split(".wrp.")[-1]


def cutout(filename, ra, dec, size):
    """FITS cutout (header, float array, astropy WCS), cached on disk."""
    p = dict(red=filename, ra=f"{ra:.6f}", dec=f"{dec:.6f}", size=str(size), format="fits")
    key = os.path.join(CACHE, "c_" + hashlib.sha1(repr(sorted(p.items())).encode()).hexdigest()[:16] + ".fits")
    if not os.path.exists(key):
        buf = get(CUT_URL, p)
        open(key, "wb").write(buf)
    with fits.open(key) as h:
        hdr = h[0].header.copy(); data = h[0].data.astype(float)
    return hdr, data, WCS(hdr)


def zp_image(h):
    """Magnitude of one count in a warp or stack (FPA.ZP is for 1 s)."""
    return float(h.get("FPA.ZP", 25.0)) + 2.5 * math.log10(float(h.get("EXPTIME", 1.0)))


def robust_sigma(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return 1.4826 * float(np.median(np.abs(x - np.median(x)))) if len(x) > 10 else float("nan")


def mean_objects(ra, dec, radius, max_ndet=8):
    """PS1 DR2 mean-table objects with at most max_ndet detections in a cone (a slow mover seen on one or two
    nights is such an object; fixed sources have many detections). One row per band measured."""
    cols = "[objID,raMean,decMean,raMeanErr,decMeanErr,epochMean,nDetections," + ",".join(
        f"{b}MeanPSFMag,{b}MeanPSFMagErr" for b in "grizy") + "]"
    txt = get(MEAN_URL, {"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": f"{radius:.5f}", "nDetections.lte": str(max_ndet),
                         "columns": cols, "pagesize": "500000"}, timeout=900).decode()
    out = []
    for r in csv.DictReader(io.StringIO(txt)):
        try:
            mjd, a, d = float(r["epochMean"]), float(r["raMean"]), float(r["decMean"])
            err = max(float(r["raMeanErr"]), float(r["decMeanErr"]), 0.05)
        except (ValueError, KeyError):
            continue
        if mjd < 50000 or a < -900:
            continue
        for b in "grizy":
            try:
                m, me = float(r[f"{b}MeanPSFMag"]), float(r[f"{b}MeanPSFMagErr"])
            except (ValueError, KeyError):
                continue
            if 5 < m < 30:
                out.append(dict(id=f"{r['objID']}{b}", obj=r["objID"], mjd=mjd, ra=a, dec=d, err=err if err < 5 else 0.3,
                                band=b, mag=m, magerr=me if 0 < me < 5 else 0.1))
    return out
