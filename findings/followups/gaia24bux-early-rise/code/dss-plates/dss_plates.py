"""Gaia24bux (AT 2024prp) on the Digitized Sky Survey plates, 1953-1997.

1. fetch: 20 arcmin cutouts of every DSS plate series that covers the star (POSS-I O and E, Quick V,
   POSS-II J, F and N; the two GSC "phase2" scans are used only if they are a different plate), and the
   Pan-STARRS1 DR2 mean catalogue within 0.17 deg. The FITS files go to the cache folder (default ./dss,
   git-ignored: the DSS images are licensed CC BY-NC-SA 4.0 and are not committed).
2. measure, on each plate:
   - Forced aperture photometry at the PS1 position of the star and of every PS1 source in the cutout.
     Aperture radius 4 arcsec on scans with 1.0 arcsec pixels (POSS-I O, POSS-II) and 5 arcsec on scans with
     1.7 arcsec pixels (POSS-I E, Quick V); sky = median in an annulus at 12-20 arcsec.
   - Noise: robust scatter of the same aperture on 400 blank-sky positions (no PS1 source within 6 arcsec).
     S/N = aperture flux / that scatter.
   - Plate limit: the PS1 magnitude at which half of the isolated PS1 stars reach S/N 3 (logistic fit).
   - Calibration in the PS1 band closest to the plate's (O, J -> g with colour g-r; E, F -> r with r-i;
     Quick V -> r with g-r; N -> i with i-z). Calibrators are isolated PS1 stars (no PS1 object with
     >= 3 detections within 8 arcsec brighter than 1.5 mag fainter than itself) with S/N > 5.
     First a cubic in instrumental magnitude plus a colour term over all calibrators (3-sigma clipped)
     gives a first estimate; then a local fit (straight line plus colour term) to calibrators within
     1.0 mag of that estimate (1.5 mag if fewer than 12). The error is the scatter of the calibrators'
     leave-one-out residuals.
   - The star's colour is taken as its PS1 DR2 mean colour (2010-2014). The magnitude shift for a colour
     0.4 mag redder is stored as a check (colour_shift_0p4).
   - S/N < 3: an upper limit (the 50 per cent limit above). 3 <= S/N < 5: a marginal detection.
   - Checks on each detection: apertures 0.75x and 1.5x the adopted radius, no colour term, the Quick V
     plate calibrated against g instead of r, and the offset of the light centroid from the PS1 position
     (compared with the same offset for the same-magnitude control stars).
   - Controls: the five isolated PS1 stars closest to r = 20.42 (the star's ZTF 2018-2022 level) with
     g, r and i, and five closest to the star's plate magnitude, run through the same steps.
3. Writes dss_plates.json and dss_plates.csv next to this script.

Run (Python 3.11+):
    uv run --no-project -q --with astropy,numpy,scipy,requests,photutils python dss_plates.py [--cache DIR]
"""

import argparse
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from scipy.optimize import curve_fit

HERE = Path(__file__).resolve().parent
RA, DEC = 347.4182, 62.4830
SIZE = 20  # arcmin
URL = "https://archive.stsci.edu/cgi-bin/dss_search"
# DSS survey -> (series, PS1 band, colour)
SURVEYS = {
    "poss1_blue": ("POSS-I O", "g", ("g", "r")),
    "poss1_red": ("POSS-I E", "r", ("r", "i")),
    "quickv": ("Quick V", "r", ("g", "r")),
    "poss2ukstu_blue": ("POSS-II J", "g", ("g", "r")),
    "poss2ukstu_red": ("POSS-II F", "r", ("r", "i")),
    "poss2ukstu_ir": ("POSS-II N", "i", ("i", "z")),
    "phase2_gsc1": (None, None, None),
    "phase2_gsc2": (None, None, None),
}
ZTF_QUIET_R = 20.42  # parent finding: clean ZTF r median 2018 to mid-2022


def get(url, params, timeout=180, tries=4):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            r.raise_for_status()
            return r.content
        except requests.RequestException as err:
            print(f"  retry {k + 1}: {err}")
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"failed: {url} {params}")


def fetch(cache):
    cache.mkdir(parents=True, exist_ok=True)

    def one(name):
        out = cache / f"{name}.fits"
        if not out.exists():
            c = get(URL, dict(v=name, r=f"{RA}", d=f"{DEC}", e="J2000", h=SIZE, w=SIZE, f="fits"))
            if c[:6] == b"SIMPLE":
                out.write_bytes(c)
            else:
                print(f"{name}: no FITS returned")

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(one, SURVEYS))
    ps1 = cache / "ps1_mean.csv"
    if not ps1.exists():
        ps1.write_bytes(get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv", dict(
            ra=RA, dec=DEC, radius=0.17, nDetections_gt=1, pagesize=200000,
            columns="[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag]"),
            timeout=300))


def header(cache, name):
    h = fits.open(cache / f"{name}.fits")[0].header
    g = lambda k: (h.get(k).strip() if isinstance(h.get(k), str) else h.get(k))
    return dict(date_obs=g("DATE-OBS"), plate=str(g("PLATEID")), survey=g("SURVEY"), emulsion=g("EMULSION"),
                filter=g("FILTER"), exposure_min=g("EXPOSURE"), label=g("PLTLABEL"))


def plates(cache):
    seen, out = set(), {}
    for name, (series, band, col) in SURVEYS.items():
        if not (cache / f"{name}.fits").exists():
            continue
        hd = header(cache, name)
        key = (hd["plate"], hd["date_obs"][:10])
        print(f"{name:16s} {hd}{'  (duplicate, not used)' if key in seen else ''}")
        if key in seen or series is None:
            continue
        seen.add(key)
        out[name] = (series, band, col, hd)
    return dict(sorted(out.items(), key=lambda kv: kv[1][3]["date_obs"]))


def ps1(cache):
    t = Table.read(io.BytesIO((cache / "ps1_mean.csv").read_bytes()), format="csv")
    m = {b: np.asarray(t[f"{b}MeanPSFMag"], float) for b in "griz"}
    for b in m:
        m[b][m[b] < -900] = np.nan
    c = SkyCoord(t["raMean"], t["decMean"], unit="deg")
    ndet = np.asarray(t["nDetections"], int)
    # magnitude used to judge blending: i, else r - 0.5, else z + 0.3
    ref = np.where(np.isfinite(m["i"]), m["i"], np.where(np.isfinite(m["r"]), m["r"] - 0.5, m["z"] + 0.3))
    return c, m, ndet, np.where(np.isfinite(ref), ref, 23.0)


def aper(img, x, y, r, a1, a2):
    pos = np.c_[x, y]
    ap, an = CircularAperture(pos, r), CircularAnnulus(pos, a1, a2)
    s = np.asarray(aperture_photometry(img, ap)["aperture_sum"], float)
    bg = []
    for mk in an.to_mask():
        v = mk.multiply(img)
        bg.append(np.nan if v is None else np.median(v[mk.data > 0]))
    return s - np.array(bg) * ap.area


def centroid_offset(img, w, c, k, pix):
    """Offset (arcsec) of the light centroid in a 9 arcsec box from the catalogue position."""
    x, y = w.world_to_pixel(c[k])
    hb = max(3, int(round(4.5 / pix)))
    xi, yi = int(round(float(x))), int(round(float(y)))
    sub = img[yi - hb:yi + hb + 1, xi - hb:xi + hb + 1]
    sub = np.clip(sub - np.median(img[yi - 4 * hb:yi + 4 * hb, xi - 4 * hb:xi + 4 * hb]), 0, None)
    yy, xx = np.mgrid[:sub.shape[0], :sub.shape[1]]
    cx, cy = (sub * xx).sum() / sub.sum() + xi - hb, (sub * yy).sum() / sub.sum() + yi - hb
    return float(np.hypot(cx - float(x), cy - float(y)) * pix)


def logistic(m, m50, w):
    return 1 / (1 + np.exp((m - m50) / w))


def r3(v):
    return None if v is None or not np.isfinite(v) else round(float(v), 3)


def run(img, x, y, bx, by, pix, rad, inside, iso, star, it, mags, band, c1, c2, colour, use_colour, loo=True):
    """Aperture photometry of every PS1 source, the plate limit and the calibrated magnitude of the star."""
    flux = aper(img, x, y, rad / pix, 12 / pix, 20 / pix)
    bflux = aper(img, bx, by, rad / pix, 12 / pix, 20 / pix)
    noise = 1.4826 * np.median(np.abs(bflux - np.median(bflux)))
    snr = flux / noise
    mag, col = mags[band], mags[c1] - mags[c2]
    if not use_colour:
        col = np.zeros_like(col)
    sel = inside & iso & star & np.isfinite(mag) & (mag > 15) & (mag < 23.5)
    (m50, wd), _ = curve_fit(logistic, mag[sel], (snr[sel] > 3).astype(float), p0=[20.0, 0.3], maxfev=20000)
    m_inst = -2.5 * np.log10(np.clip(flux, 1e-6, None))
    cal0 = inside & iso & star & np.isfinite(mag) & np.isfinite(col) & (snr > 5) & (mag > 13)
    cal0[it] = False
    A3 = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, mm ** 2, mm ** 3, cc]
    A1 = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, cc]

    def fit(design, s):
        s = s.copy()
        for _ in range(6):
            coef, *_ = np.linalg.lstsq(design(m_inst[s], col[s]), mag[s], rcond=None)
            res = mag - design(m_inst, col) @ coef
            s &= np.abs(res) < 3 * max(1.4826 * np.median(np.abs(res[s])), 0.05)
        return coef, s

    g_coef, g_sel = fit(A3, cal0)

    def calib(k, colour, excl=None):
        m0 = float((A3(np.array([m_inst[k]]), np.array([colour])) @ g_coef)[0])
        for win in (1.0, 1.5, 2.0):
            s = cal0 & (np.abs(mag - m0) < win)
            if excl is not None:
                s[excl] = False
            if s.sum() >= 12:
                break
        coef, s = fit(A1, s)
        mm = float((A1(np.array([m_inst[k]]), np.array([colour])) @ coef)[0])
        loo_ = []
        for j in (np.where(s)[0] if loo else []):
            s2 = s.copy()
            s2[j] = False
            cf, *_ = np.linalg.lstsq(A1(m_inst[s2], col[s2]), mag[s2], rcond=None)
            loo_.append(mag[j] - (A1(np.array([m_inst[j]]), np.array([col[j]])) @ cf)[0])
        cr = col[s]
        return dict(mag=round(mm, 2), err=round(float(np.std(loo_)), 2) if loo_ else None, n_cal=int(s.sum()), window=win,
                    colour_term=round(float(coef[2]), 3), colour_shift_0p4=round(float(coef[2]) * 0.4, 2),
                    cal_colour_range=[round(float(np.percentile(cr, 5)), 2), round(float(np.percentile(cr, 95)), 2)])

    res = calib(it, colour) if snr[it] >= 3 else None
    tm = res["mag"] if res else None
    return res, tm, snr, m50, calib


def measure(cache):
    use = plates(cache)
    c, mags, ndet, ref = ps1(cache)
    target = SkyCoord(RA, DEC, unit="deg")
    sep = c.separation(target).arcsec
    it = int(np.argmin(sep))
    neigh = [dict(sep_arcsec=round(float(sep[k]), 1), n_detections=int(ndet[k]), **{b: r3(mags[b][k]) for b in "griz"})
             for k in np.argsort(sep) if k != it and sep[k] < 12]
    tcol = {"g-r": float(mags["g"][it] - mags["r"][it]), "r-i": float(mags["r"][it] - mags["i"][it]),
            "i-z": float(mags["i"][it] - mags["z"][it])}
    print("target PS1 mean", {b: r3(mags[b][it]) for b in "griz"}, "neighbours within 12 arcsec:", neigh)
    # isolation: no PS1 object with >= 3 detections within 8 arcsec brighter than (own ref + 1.5)
    iso = np.ones(len(c), bool)
    a1, a2, d2, _ = c.search_around_sky(c, 8 * u.arcsec)
    for a, b, d in zip(a1, a2, d2.arcsec):
        if a != b and d > 1.5 and ndet[b] >= 3 and ref[b] < ref[a] + 1.5:
            iso[a] = False
    star = np.isfinite(mags["g"]) & np.isfinite(mags["r"]) & np.isfinite(mags["i"]) & (ndet >= 5)
    ok = iso & star & (sep > 20) & (sep < 360)
    ctrl_q = [int(k) for k in np.where(ok)[0][np.argsort(np.abs(mags["r"][ok] - ZTF_QUIET_R))[:5]]]
    rng = np.random.default_rng(42)
    out = dict(target=dict(ps1_sep_arcsec=round(float(sep[it]), 2), ps1_mean={b: r3(mags[b][it]) for b in "griz"},
                           ps1_colours={k: round(v, 3) for k, v in tcol.items()}, target_isolated=bool(iso[it])),
               neighbours_within_12arcsec=neigh, plates={})
    rows = []
    for name, (series, band, (c1, c2), hd) in use.items():
        h = fits.open(cache / f"{name}.fits")[0]
        img, w = h.data.astype(float), WCS(h.header)
        pix = float(abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value))
        rad = 4.0 if pix < 1.3 else 5.0
        x, y = w.world_to_pixel(c)
        edge = 25 / pix
        inside = (x > edge) & (y > edge) & (x < img.shape[1] - edge) & (y < img.shape[0] - edge)
        bx, by = rng.uniform(edge, img.shape[1] - edge, 5000), rng.uniform(edge, img.shape[0] - edge, 5000)
        _, d, _ = w.pixel_to_world(bx, by).match_to_catalog_sky(c)
        bx, by = bx[d.arcsec > 6][:400], by[d.arcsec > 6][:400]
        res, tm, snr, m50, calib = run(img, x, y, bx, by, pix, rad, inside, iso, star, it, mags, band, c1, c2,
                                       tcol[f"{c1}-{c2}"], True)
        colour = tcol[f"{c1}-{c2}"]
        mag, col = mags[band], mags[c1] - mags[c2]
        checks = {}
        if res:
            for lab, rr, uc in (("aperture_x0.75", 0.75 * rad, True), ("aperture_x1.5", 1.5 * rad, True),
                                ("no_colour_term", rad, False)):
                r_, *_ = run(img, x, y, bx, by, pix, rr, inside, iso, star, it, mags, band, c1, c2, colour, uc,
                             loo=False)
                checks[lab] = r_["mag"] if r_ else None
            if name == "quickv":  # the same plate calibrated against PS1 g instead of r
                r_, *_ = run(img, x, y, bx, by, pix, rad, inside, iso, star, it, mags, "g", "g", "r", colour, True,
                             loo=False)
                checks["quickv_in_g"] = r_["mag"] if r_ else None
            checks["centroid_offset_arcsec"] = round(centroid_offset(img, w, c, it, pix), 2)
        bflux = aper(img, bx, by, rad / pix, 12 / pix, 20 / pix)
        ok2 = ok & np.isfinite(mag) & inside & (snr > 0)
        ctrl_m = [] if tm is None else [int(k) for k in np.where(ok2)[0][np.argsort(np.abs(mag[ok2] - tm))[:5]]]
        controls_m = []
        for k in ctrl_m:
            cr_ = calib(k, float(col[k]), excl=k) if snr[k] >= 3 else None
            controls_m.append(dict(ps1=round(float(mag[k]), 2), snr=round(float(snr[k]), 1),
                                   plate=cr_["mag"] if cr_ else None,
                                   centroid_offset_arcsec=round(centroid_offset(img, w, c, k, pix), 2)))
        date = hd["date_obs"][:10]
        status = "detected" if snr[it] >= 5 else ("marginal" if snr[it] >= 3 else "not detected")
        rec = dict(series=series, survey_key=name, plate=hd["plate"], label=hd["label"], date=date,
                   decimal_year=round(float(Time(date).decimalyear), 3), emulsion=hd["emulsion"], filter=hd["filter"],
                   exposure_min=hd["exposure_min"], ps1_band=band, colour=f"{c1}-{c2}", target_colour=round(colour, 2),
                   pixel_arcsec=round(pix, 3), aperture_arcsec=rad, limit_50pct_snr3=round(float(m50), 2),
                   target_snr=round(float(snr[it]), 1), status=status,
                   target_mag=tm, target_mag_err=res["err"] if res else None, calibration=res,
                   controls_quiescent_level=[dict(ps1=round(float(mag[k]), 2), snr=round(float(snr[k]), 1))
                                             for k in ctrl_q],
                   controls_same_mag=controls_m, checks=checks)
        out["plates"][name] = rec
        rows.append(dict(series=series, plate=hd["plate"], label=hd["label"], date=date,
                         decimal_year=rec["decimal_year"], ps1_band=band, limit_50pct_snr3=rec["limit_50pct_snr3"],
                         target_snr=rec["target_snr"], status=status, target_mag=tm, target_mag_err=rec["target_mag_err"],
                         n_cal=res["n_cal"] if res else None, colour_shift_0p4=res["colour_shift_0p4"] if res else None))
        print(f"{series:10s} {date} {hd['plate']:5s} {band}: limit {m50:.2f}; star S/N {snr[it]:.1f} -> "
              f"{tm} +/- {rec['target_mag_err']} ({status}); cal {res}; quiescent-level controls S/N "
              f"{[cc['snr'] for cc in rec['controls_quiescent_level']]}; same-mag controls {controls_m}; checks {checks}")
    (HERE / "dss_plates.json").write_text(json.dumps(out, indent=1))
    Table(rows=[[r_[k] for k in rows[0]] for r_ in rows], names=list(rows[0])).write(
        HERE / "dss_plates.csv", overwrite=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=str(HERE / "dss"))
    a = ap.parse_args()
    try:
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    except Exception:
        pass
    fetch(Path(a.cache))
    measure(Path(a.cache))
