"""Forced, trailed-PSF matched-filter photometry of ELS25A on KiDS DR5 coadd cutouts, with an empirical null.

For each coadd (kids.json from kids_cutouts.py):
 1. Zero point: aperture (2" diameter... 3" for the zp) photometry of Legacy Surveys DR10 PSF-type sources
    (catalog mags in the same band, 18.5-22) -> median offset.
 2. Model: Gaussian PSF (FWHM = header PSF_FWHM) moved along the predicted track through each exposure (start to end,
    20 sub-steps), summed over the exposures with equal weight = what the coadd holds for a mover.
 3. Matched-filter flux at the predicted place, F = sum(m d) / sum(m m), after a local background (median in a
    6-12" annulus). Null: the same estimator at 2000 random places in the cutout, excluding places within 4" of any
    LS DR10 source; sigma_F = robust std of the null; S/N = F / sigma_F; p = fraction of nulls >= F.
 4. Expected S/N for the predicted magnitude (V from H_V = 9.72, colours from the finding page: g-V = +0.36,
    r-V = -0.23, i-V = -0.50, from g, r, i = 24.32, 23.73, 23.46 and V = g - 0.59 (g-r) - 0.01).
 5. Optional scan: offsets along the predicted track's direction of the 2025-2026-only orbit's uncertainty.

python forced.py kids.json OUT.json
"""
import io, json, math, sys
from pathlib import Path
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

COL = {"g": 0.36, "r": -0.23, "i": -0.50}
rng = np.random.default_rng(5)


DATALAB = "https://datalab.noirlab.edu/query/query"
DL_ANON = "anonymous.0.0.anon_access"       # NOIRLab Data Lab's public anonymous token


def datalab_sql(sql, tries=5):
    """Synchronous anonymous SQL query on NOIRLab Data Lab, CSV rows as dicts (retried when the server is busy)."""
    import csv, io, time
    last = None
    for k in range(tries):
        try:
            r = requests.get(DATALAB, params=dict(sql=sql, ofmt="csv", out="", **{"async": "False"}),
                             headers={"X-DL-AuthToken": DL_ANON, "X-DL-TimeoutRequest": "600"}, timeout=900)
            if r.status_code == 200 and not r.text.lstrip().startswith(("Error", "<")):
                return list(csv.DictReader(io.StringIO(r.text)))
            last = f"HTTP {r.status_code}: {r.text[:200]}"
        except requests.RequestException as e:
            last = e
        time.sleep(20 * (k + 1))
    raise RuntimeError(f"Data Lab query failed: {last}")


def ls_cat(ra, dec, half_deg):
    """Legacy Surveys DR10 Tractor sources around (ra, dec) (NOIRLab Data Lab table ls_dr10.tractor)."""
    q = ("SELECT ra, dec, type, flux_g, flux_r, flux_i, shape_r FROM ls_dr10.tractor "
         f"WHERE q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, {half_deg * 1.42:.5f})")
    out = []
    for r in datalab_sql(q):
        out.append(dict(ra=float(r["ra"]), dec=float(r["dec"]), type=r["type"].strip(),
                        flux={b: float(r[f"flux_{b}"] or 0) for b in "gri"}, shape_r=float(r["shape_r"] or 0)))
    return out


def model(shape, xy_tracks, fwhm_pix, sub=20):
    """Sum over exposures of a Gaussian moving from start to end of each exposure (pixel coords)."""
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    s = fwhm_pix / 2.3548
    m = np.zeros(shape)
    for (x0, y0), (x1, y1) in xy_tracks:
        for f in np.linspace(0, 1, sub):
            x, y = x0 + f * (x1 - x0), y0 + f * (y1 - y0)
            m += np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s * s))
    return m / m.sum()


def mf_flux(img, cx, cy, tracks_rel, fwhm_pix, box=None):
    """Matched filter flux of the trailed model centred near (cx, cy); tracks_rel are offsets from (cx, cy)."""
    n = box or int(max(12, 3 * fwhm_pix + max(abs(np.array(tracks_rel)).ravel())))
    xi, yi = int(round(cx)), int(round(cy))
    if xi - 2 * n < 0 or yi - 2 * n < 0 or xi + 2 * n >= img.shape[1] or yi + 2 * n >= img.shape[0]:
        return np.nan
    st = img[yi - n:yi + n + 1, xi - n:xi + n + 1]
    if not np.isfinite(st).all():
        return np.nan
    big = img[yi - 2 * n:yi + 2 * n + 1, xi - 2 * n:xi + 2 * n + 1]
    yy, xx = np.mgrid[-2 * n:2 * n + 1, -2 * n:2 * n + 1]
    rr = np.hypot(xx, yy)
    bg = np.nanmedian(big[(rr > n) & (rr < 2 * n)])
    trs = [((cx - xi + n + a[0], cy - yi + n + a[1]), (cx - xi + n + b[0], cy - yi + n + b[1])) for a, b in tracks_rel]
    m = model(st.shape, trs, fwhm_pix)
    return float(np.sum(m * (st - bg)) / np.sum(m * m))


def aper(img, x, y, r):
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    d = np.hypot(xx - x, yy - y)
    ann = img[(d > r + 4) & (d < r + 10)]
    return float(np.nansum(img[d < r] - np.nanmedian(ann)))


def one(k):
    h = fits.open(k["sci"])[0]
    img = h.data.astype(float)
    w = WCS(h.header)
    pix = abs(h.header["CD1_1"]) * 3600
    fwhm = h.header["PSF_FWHM"] / pix
    band = k["label"].split("_")[-1][0]
    cx, cy = (float(v) for v in w.all_world2pix(k["ra"], k["dec"], 0))
    # start/end of each exposure: the per-exposure mid places, fitted linearly in time
    ex = k["exposures"]
    t = np.array([e["mjd_mid"] for e in ex])
    X = np.array([w.all_world2pix(e["ra"], e["dec"], 0) for e in ex], float)
    A = np.polyfit(t, X, 1) if len(t) > 1 else np.array([[0.0, 0.0], X[0]])
    rel = []
    for e in ex:
        t0, t1 = e["mjd_start"], e["mjd_start"] + e["exptime"] / 86400
        xs, ys = np.polyval(A[:, 0], [t0, t1]), np.polyval(A[:, 1], [t0, t1])
        rel.append(((xs[0] - cx, ys[0] - cy), (xs[1] - cx, ys[1] - cy)))
    F = mf_flux(img, cx, cy, rel, fwhm)
    # catalogue for the zero point and the null mask
    half = img.shape[0] * pix / 3600 / 2
    cat = ls_cat(k["ra"], k["dec"], half)
    xy = np.array([w.all_world2pix(c["ra"], c["dec"], 0) for c in cat], float) if cat else np.zeros((0, 2))
    zps = []
    for c, (x, y) in zip(cat, xy):
        f = c["flux"].get(band, 0)
        if c["type"] == "PSF" and f > 0 and 18.5 < 22.5 - 2.5 * math.log10(f) < 22.0 and 20 < x < img.shape[1] - 20 and 20 < y < img.shape[0] - 20:
            fa = aper(img[int(y) - 20:int(y) + 21, int(x) - 20:int(x) + 21], 20 + x - int(x), 20 + y - int(y), 1.5 / pix * 2)
            if fa > 0:
                zps.append(22.5 - 2.5 * math.log10(f) + 2.5 * math.log10(fa))
    zp = float(np.median(zps)) if zps else np.nan
    # matched-filter flux of a point source needs the same aperture correction as the model: calibrate the MF on the stars too
    mfz = []
    for c, (x, y) in zip(cat, xy):
        f = c["flux"].get(band, 0)
        if c["type"] == "PSF" and f > 0 and 18.5 < 22.5 - 2.5 * math.log10(f) < 22.0:
            fm = mf_flux(img, x, y, [((0, 0), (0, 0))], fwhm)
            if np.isfinite(fm) and fm > 0:
                mfz.append(22.5 - 2.5 * math.log10(f) + 2.5 * math.log10(fm))
    zp_mf = float(np.median(mfz)) if mfz else np.nan
    # null
    nulls = []
    tries = 0
    while len(nulls) < 2000 and tries < 20000:
        tries += 1
        x, y = rng.uniform(40, img.shape[1] - 40), rng.uniform(40, img.shape[0] - 40)
        if len(xy) and np.min(np.hypot(xy[:, 0] - x, xy[:, 1] - y)) * pix < 4.0:
            continue
        v = mf_flux(img, x, y, rel, fwhm)
        if np.isfinite(v):
            nulls.append(v)
    nulls = np.array(nulls)
    sig = 1.4826 * np.median(np.abs(nulls - np.median(nulls)))
    Vp = k["V"]
    mag_pred = Vp + COL[band]
    # the trailed model is normalised to unit total flux, so its MF flux of a point source ~ the total flux; for a
    # trailed source the same zp_mf applies (both are total-flux estimators of their own model)
    F_pred = 10 ** (-0.4 * (mag_pred - zp_mf)) if np.isfinite(zp_mf) else np.nan
    near = min((float(np.hypot(*(xy[i] - [cx, cy]))) * pix for i in range(len(xy))), default=99)
    res = dict(label=k["label"], band=band, utc_mean=k["utc_mean"], fwhm_arcsec=h.header["PSF_FWHM"], depth=h.header.get("ABMAGLIM"),
               trail_arcsec=float(np.hypot(*(np.array(rel[-1][1]) - np.array(rel[0][0]))) * pix),
               zp_aper=zp, n_zp=len(zps), zp_mf=zp_mf, n_zp_mf=len(mfz), flux=F, sigma=float(sig), snr=float(F / sig),
               p_null=float(np.mean(nulls >= F)), n_null=len(nulls), V_pred=Vp, mag_pred=mag_pred,
               snr_expected=float(F_pred / sig), mag_measured=float(zp_mf - 2.5 * math.log10(F)) if F > 0 else None,
               mag_5sig_limit=float(zp_mf - 2.5 * math.log10(5 * sig)), nearest_ls_source_arcsec=near)
    print(json.dumps(res))
    return res


if __name__ == "__main__":
    K = json.load(open(sys.argv[1]))
    out = []
    for k in K:
        try:
            out.append(one(k))
        except Exception as e:
            print(k["label"], "failed:", e)
            out.append(dict(label=k["label"], error=str(e)))
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
