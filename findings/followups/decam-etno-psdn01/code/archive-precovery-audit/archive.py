"""Small archive and image helpers for the PSDN01 precovery audit (public services only).

- NOIRLab Astro Data Archive: advanced search (JSON POST) for DECam InstCal exposures, SIA (vohdu) for the CCD of an
  exposure at a position, and single-HDU retrieval.
- NOIRLab Data Lab query service (anonymous) for the NOIRLab Source Catalog DR2.
- Pan-STARRS1 image server: file lists (ps1filenames.py) and FITS cutouts (fitscut.cgi).
- WCS from a stored header dict (astropy handles the DECam TPV distortion), robust scatter.
"""
import io, json, math, time, warnings

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")
HDR = {"User-Agent": "skydex-psdn01-audit"}
NOIRLAB = "https://astroarchive.noirlab.edu"
DATALAB = "https://datalab.noirlab.edu/query/query"
DATALAB_ANON_TOKEN = "anonymous.0.0.anon_access"      # Data Lab's public anonymous token
PS1 = "https://ps1images.stsci.edu/cgi-bin"


def request(method, url, tries=4, timeout=600, **kw):
    """HTTP with retries on network errors and 5xx; 4xx raised at once."""
    last = None
    for k in range(tries):
        try:
            r = requests.request(method, url, headers=HDR, timeout=timeout, **kw)
            if r.status_code < 500:
                r.raise_for_status()
                return r
            last = RuntimeError(f"HTTP {r.status_code} for {url[:120]}")
        except requests.HTTPError:
            raise
        except requests.RequestException as e:
            last = e
        time.sleep(5 * (k + 1))
    raise last


# ------------------------------------------------------------------ NOIRLab archive
def decam_search(caldat_lo, caldat_hi, ra_lo, ra_hi, dec_lo, dec_hi):
    """DECam InstCal image products in a calendar-date range and an RA/Dec box (deg)."""
    body = dict(outfields=["md5sum", "archive_filename", "ra_center", "dec_center", "dateobs_center", "exposure",
                           "ifilter", "release_date"],
                search=[["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"],
                        ["caldat", caldat_lo, caldat_hi], ["ra_center", ra_lo, ra_hi], ["dec_center", dec_lo, dec_hi]])
    r = request("POST", f"{NOIRLAB}/api/adv_search/find/?limit=50000", json=body)
    return r.json()[1:]                     # first element is the query echo


def decam_ccds(archive_filename, ra, dec, size_deg=0.25):
    """[(separation deg, HDU number counted from the primary = 0)] of an exposure's CCDs near (ra, dec), nearest first."""
    base = archive_filename.split("/")[-1].replace(".fits.fz", "")
    r = request("GET", f"{NOIRLAB}/api/sia/vohdu", params=dict(POS=f"{ra:.5f},{dec:.5f}", SIZE=str(size_deg),
                instrument="decam", proc_type="instcal", prod_type="image", archive_filename=base, format="json"))
    out = []
    for x in r.json()[1:]:
        url = x.get("url", "")
        if "hdus=" not in url:
            continue
        # the SIA URL numbers image extensions from 0; the retrieve call numbers HDUs with the primary as 0
        # (checked on EXPNUM 969792: SIA 33 -> HDU 34 = CCD N3, which holds the 2021-02-28 position)
        ext = int(url.split("hdus=")[1].split(",")[-1]) + 1
        sep = math.hypot((x["ra_center"] - ra) * math.cos(math.radians(dec)), x["dec_center"] - dec)
        out.append((sep, ext))
    return sorted(out)


def decam_hdu(md5, ext):
    """(primary header, CCD header, CCD image) of one extension; None if the archive refuses (proprietary)."""
    try:
        r = request("GET", f"{NOIRLAB}/api/retrieve/{md5}/", params=dict(hdus=f"0,{ext}"), timeout=1200)
    except requests.HTTPError as e:
        if e.response is not None and e.response.status_code in (401, 403):
            return None
        raise
    if not r.content.startswith(b"SIMPLE"):
        return None
    with fits.open(io.BytesIO(r.content)) as h:
        return h[0].header, h[1].header, np.asarray(h[1].data, np.float64)


def header_to_dict(h):
    return {k: str(v) for k, v in h.items() if k not in ("COMMENT", "HISTORY", "")}


def wcs_from_dict(d):
    """astropy WCS from a header stored as strings (numbers converted back)."""
    H = fits.Header()
    for k, v in d.items():
        try:
            v = float(v)
        except ValueError:
            pass
        try:
            H[k] = v
        except (ValueError, KeyError):
            pass
    return WCS(H)


# ------------------------------------------------------------------ Data Lab (NSC DR2)
def datalab(sql, tries=5):
    """Rows (dicts) of a synchronous anonymous Data Lab SQL query, CSV output."""
    import csv
    last = None
    for k in range(tries):
        try:
            r = requests.get(DATALAB, params=dict(sql=sql, ofmt="csv", out="", **{"async": "False"}),
                             headers={**HDR, "X-DL-AuthToken": DATALAB_ANON_TOKEN, "X-DL-TimeoutRequest": "600"},
                             timeout=900)
            if r.ok and not r.text.lstrip().startswith(("Error", "<")):
                return list(csv.DictReader(io.StringIO(r.text)))
            last = RuntimeError(r.text[:200])
        except requests.RequestException as e:
            last = e
        time.sleep(20 * (k + 1))
    raise last


# ------------------------------------------------------------------ Pan-STARRS1 images
def ps1_list(ra, dec, kind, filters):
    r = request("GET", f"{PS1}/ps1filenames.py", params=dict(ra=f"{ra:.6f}", dec=f"{dec:.6f}", type=kind, filters=filters))
    lines = [ln for ln in r.text.splitlines() if ln.strip()]
    head = lines[0].split()
    return [dict(zip(head, ln.split())) for ln in lines[1:]]


def ps1_cutout(filename, ra, dec, size, cache_dir=None):
    """(header, image) of a FITS cutout of a PS1 warp or stack, cached on disk."""
    import hashlib
    from pathlib import Path
    key = hashlib.sha1(f"{filename}|{ra:.6f}|{dec:.6f}|{size}".encode()).hexdigest()[:20]
    f = Path(cache_dir) / f"{key}.fits" if cache_dir else None
    if f is not None and f.exists():
        buf = f.read_bytes()
    else:
        buf = request("GET", f"{PS1}/fitscut.cgi", params=dict(red=filename, ra=f"{ra:.6f}", dec=f"{dec:.6f}",
                      size=str(size), format="fits"), timeout=300).content
        if f is not None:
            f.write_bytes(buf)
    with fits.open(io.BytesIO(buf)) as h:
        return h[0].header, np.asarray(h[0].data, np.float64)


# ------------------------------------------------------------------ statistics
def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size < 10:
        return np.nan
    return 1.4826 * float(np.median(np.abs(x - np.median(x))))
