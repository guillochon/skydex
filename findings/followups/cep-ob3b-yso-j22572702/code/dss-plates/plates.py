#!/usr/bin/env python3
"""Brightness of 2MASS J22572702+6241074 on the six Digitized Sky Survey plates (1953-1993).

Steps
1. Fetch 15 arcmin DSS cutouts of every DSS survey at the star (POSS-I O and E, Quick V, POSS-II J, F, N; the
   phase2_gsc1/gsc2 products repeat the Quick-V and POSS-II F plates and are dropped) into dss/ next to this
   script. The cutouts are not committed: the DSS images are licensed CC BY-NC-SA 4.0.
2. Fetch the Pan-STARRS1 DR2 mean catalogue of the field (cached in dss/) for the comparison stars.
3. Aperture photometry of the star and of every PS1 star on each plate (adopted radius 4 arcsec; background is
   the median in a 15-25 arcsec annulus; 3 and 6 arcsec are kept as checks).
4. Calibration on each plate, local to the star: isolated PS1 point sources (no PS1 source within 7 arcsec
   brighter than 2 mag fainter than itself, in r or else i; PSF minus Kron i < 0.05; at least 10 PS1 detections) within
   1.5 mag of the star's plate magnitude, fitted with a line in instrumental magnitude plus a linear colour
   term, clipped at 3 sigma. The star's plate magnitude is first estimated from a cubic fit over all stars,
   then the local fit is iterated twice. Plate band -> PS1 band and colour: O, J, Quick V -> g (g-r);
   E, F -> r (r-i); N -> i (i-z).
5. Errors: the leave-one-out scatter of the comparison stars (calibration), the star's own photon/grain noise
   from the scatter of the aperture flux at 400 blank positions (S/N), and the colour-term error from the
   uncertainty of the star's colour, added in quadrature.
6. The star's colour is not constant (it is a strongly variable young star). It is taken from near-simultaneous
   pairs of its own PS1 DR2 single-epoch detections (ps1_detections.csv): the median and half-range of all
   pairs within 45 days, with a floor of 0.2 mag on the error.
7. Limit: the magnitude at which the 4 arcsec aperture flux is 5 times the blank-position scatter, from the
   cubic calibration (approximate, since it extrapolates a non-linear plate response).

Writes plates.json and plates.csv next to this script. Run from the repository root:
    python3 findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/plates.py
Needs numpy, scipy, astropy, photutils, requests.
"""
import io
import json
import time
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

HERE = Path(__file__).resolve().parent
DSS = HERE / "dss"
RA, DEC = 344.36258, 62.68539          # ZTF/parent-finding position (Gaia epoch; proper motion is < 5 mas/yr)
SIZE_ARCMIN = 15
SURVEYS = {  # DSS name -> (label, PS1 band, colour)
    "poss1_blue": ("POSS-I O", "g", ("g", "r")),
    "poss1_red": ("POSS-I E", "r", ("r", "i")),
    "quickv": ("Quick V", "g", ("g", "r")),
    "poss2ukstu_blue": ("POSS-II J", "g", ("g", "r")),
    "poss2ukstu_red": ("POSS-II F", "r", ("r", "i")),
    "poss2ukstu_ir": ("POSS-II N", "i", ("i", "z")),
    "phase2_gsc1": (None, None, None),
    "phase2_gsc2": (None, None, None),
}
APERTURES = (4.0, 3.0, 6.0)   # arcsec; the first is adopted
ANNULUS = (15.0, 25.0)


def get(params, url, timeout):
    for k in range(4):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            r.raise_for_status()
            return r.content
        except requests.RequestException as err:
            print(f"retry {k + 1}: {err}")
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"failed: {url}")


def fetch():
    DSS.mkdir(exist_ok=True)
    for name in SURVEYS:
        out = DSS / f"{name}.fits"
        if not out.exists():
            c = get(dict(v=name, r=f"{RA}", d=f"{DEC}", e="J2000", h=SIZE_ARCMIN, w=SIZE_ARCMIN, f="fits"),
                    "https://archive.stsci.edu/cgi-bin/dss_search", 300)
            if c[:6] == b"SIMPLE":
                out.write_bytes(c)
    cache = DSS / "ps1_mean.csv"
    if not cache.exists():
        cache.write_bytes(get(dict(ra=RA, dec=DEC, radius=0.13, nDetections_gt=2, pagesize=100000,
                                   columns="objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,"
                                           "zMeanPSFMag,iMeanKronMag"),
                              "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv", 90))
    det = HERE / "ps1_detections.csv"
    if not det.exists():
        det.write_bytes(get(dict(ra=RA, dec=DEC, radius=1.5 / 3600, pagesize=10000,
                                 columns="objID,obsTime,filterID,psfFlux,psfFluxErr,psfQfPerfect"),
                            "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv", 90))


def header(name):
    h = fits.getheader(DSS / f"{name}.fits")
    return {k: (h.get(k).strip() if isinstance(h.get(k), str) else h.get(k))
            for k in ("DATE-OBS", "PLATEID", "PLTLABEL", "SURVEY", "EMULSION", "FILTER", "EXPOSURE")}


def mid_time(hd):
    """Mid-exposure UTC. POSS-I DSS clock = start in decimal hours; others: clock used as given (hh:mm), the
    convention matters at the hour level only, which is irrelevant here."""
    date, clock = hd["DATE-OBS"][:10], hd["DATE-OBS"][11:16]
    hh, mm = (int(x) for x in clock.split(":"))
    jd0 = Time(date, scale="utc").jd
    if hd["SURVEY"].startswith("POSSI-"):
        return Time(jd0 + (hh + mm / 100) / 24 + hd["EXPOSURE"] / 2 / 1440, format="jd")
    if mm >= 60:  # POSS-II headers also use decimal hours (e.g. 06:88)
        return Time(jd0 + (hh + mm / 100) / 24 + hd["EXPOSURE"] / 2 / 1440, format="jd")
    return Time(jd0 + (hh + mm / 60) / 24, format="jd")


def plates():
    seen, out = set(), {}
    for name, (label, band, col) in SURVEYS.items():
        if not (DSS / f"{name}.fits").exists():
            print(f"{name}: no plate")
            continue
        hd = header(name)
        key = (hd["PLATEID"], hd["DATE-OBS"][:10])
        if key in seen or label is None:
            continue
        seen.add(key)
        out[name] = dict(label=label, band=band, col=col, hd=hd)
    return dict(sorted(out.items(), key=lambda kv: kv[1]["hd"]["DATE-OBS"]))


def ps1_field():
    cat = Table.read(io.BytesIO((DSS / "ps1_mean.csv").read_bytes()), format="csv")
    mags = {b: np.asarray(cat[f"{b}MeanPSFMag"], float) for b in "griz"}
    for b in mags:
        mags[b][mags[b] < -900] = np.nan
    kron = np.asarray(cat["iMeanKronMag"], float)
    kron[kron < -900] = np.nan
    c = SkyCoord(cat["raMean"], cat["decMean"], unit="deg")
    point = ((mags["i"] - kron) < 0.05) & (np.asarray(cat["nDetections"]) >= 10)
    iso = np.ones(len(cat), bool)
    a1, a2, _, _ = c.search_around_sky(c, 7 * u.arcsec)
    ref = np.where(np.isfinite(mags["r"]), mags["r"], mags["i"])
    for a, b in zip(a1, a2):
        if a != b and np.isfinite(ref[b]) and (not np.isfinite(ref[a]) or ref[b] < ref[a] + 2.0):
            iso[a] = False
    return c, mags, point & iso


def target_colours():
    """Colours of the star from its own PS1 single-epoch detections, pairs within 45 days."""
    t = Table.read(HERE / "ps1_detections.csv", format="csv")
    t = t[(t["psfFlux"] > 0) & (t["psfQfPerfect"] > 0.8)]
    mjd, band = np.asarray(t["obsTime"], float), np.array(["grizy"[f - 1] for f in t["filterID"]])
    m = -2.5 * np.log10(np.asarray(t["psfFlux"], float)) + 8.90
    out, rows = {}, []
    for b1, b2 in (("g", "r"), ("r", "i"), ("i", "z")):
        pairs = []
        for k in np.where(band == b1)[0]:
            j = np.where(band == b2)[0]
            if len(j) == 0:
                continue
            jj = j[np.argmin(np.abs(mjd[j] - mjd[k]))]
            if abs(mjd[jj] - mjd[k]) < 45:
                pairs.append(m[k] - m[jj])
        pairs = np.array(pairs)
        med = float(np.median(pairs))
        err = max(0.2, float((pairs.max() - pairs.min()) / 2))
        out[f"{b1}-{b2}"] = dict(value=round(med, 2), err=round(err, 2), n_pairs=int(len(pairs)),
                                 min=round(float(pairs.min()), 2), max=round(float(pairs.max()), 2))
    for b in "griz":
        s = m[band == b]
        tt = mjd[band == b]
        rows.append((b, len(s), round(float(s.min()), 2), round(float(s.max()), 2)))
        out[f"ps1_{b}_range"] = dict(n=int(len(s)), brightest=round(float(s.min()), 2),
                                     faintest=round(float(s.max()), 2),
                                     years=[round(float(Time(tt.min(), format='mjd').decimalyear), 2),
                                            round(float(Time(tt.max(), format='mjd').decimalyear), 2)])
    return out


def background(img, annulus):
    out = []
    for mk in annulus.to_mask():
        v = mk.multiply(img)
        vv = v[mk.data > 0] if v is not None else np.array([np.nan])
        med = np.median(vv)
        for _ in range(3):  # clip stars in the annulus
            sd = 1.4826 * np.median(np.abs(vv - med))
            vv = vv[np.abs(vv - med) < 3 * max(sd, 1e-6)]
            med = np.median(vv)
        out.append(med)
    return np.array(out)


def instr(img, x, y, r_pix, pix):
    pos = np.c_[x, y]
    ap = CircularAperture(pos, r_pix)
    an = CircularAnnulus(pos, ANNULUS[0] / pix, ANNULUS[1] / pix)
    return np.asarray(aperture_photometry(img, ap)["aperture_sum"], float) - background(img, an) * ap.area


def measure_plate(name, p, c, mags, good_cat, tcol):
    h = fits.open(DSS / f"{name}.fits")[0]
    img, w = h.data.astype(float), WCS(h.header)
    pix = float(abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value))
    band, (c1, c2) = p["band"], p["col"]
    tgt = SkyCoord(RA, DEC, unit="deg")
    x, y = w.world_to_pixel(c)
    xt, yt = (float(v) for v in w.world_to_pixel(tgt))
    edge = ANNULUS[1] / pix + 3
    inside = (x > edge) & (y > edge) & (x < img.shape[1] - edge) & (y < img.shape[0] - edge)
    mag, col = mags[band], mags[c1] - mags[c2]
    sep_t = c.separation(tgt).arcsec
    good = good_cat & inside & np.isfinite(mag) & np.isfinite(col) & (sep_t > 30)
    # blank positions: > 12 arcsec from any PS1 source, for the noise of an aperture sum
    rng = np.random.default_rng(1953)
    bx, by = [], []
    from scipy.spatial import cKDTree
    tree = cKDTree(np.c_[x, y])
    while len(bx) < 400:
        px, py = rng.uniform(edge, img.shape[1] - edge), rng.uniform(edge, img.shape[0] - edge)
        if tree.query([px, py])[0] * pix > 12 and np.hypot(px - xt, py - yt) * pix > 60:
            bx.append(px)
            by.append(py)
    res = {}
    for rarc in APERTURES:
        rp = rarc / pix
        fl = np.full(len(c), np.nan)
        fl[good] = instr(img, x[good], y[good], rp, pix)
        ft = float(instr(img, [xt], [yt], rp, pix)[0])
        fb = instr(img, np.array(bx), np.array(by), rp, pix)
        noise = 1.4826 * float(np.median(np.abs(fb - np.median(fb))))
        snr = ft / noise
        m = -2.5 * np.log10(np.clip(fl, 1e-3, None))
        ok = good & (fl > 3 * noise)
        # 1) cubic over all stars -> first estimate and limit
        cub = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, mm ** 2, mm ** 3, cc]
        sel = ok & (mag > 12) & (mag < 22)
        for _ in range(5):
            cf, *_ = np.linalg.lstsq(cub(m[sel], col[sel]), mag[sel], rcond=None)
            rr = mag - cub(m, col) @ cf
            sel &= np.abs(rr) < 3 * max(1.4826 * np.median(np.abs(rr[sel])), 0.05)
        mt = -2.5 * np.log10(max(ft, noise))      # if not detected, at the 1-sigma flux
        est = float((cub(np.array([mt]), np.array([tcol["value"]])) @ cf)[0])
        lim5 = float((cub(np.array([-2.5 * np.log10(5 * noise)]), np.array([tcol["value"]])) @ cf)[0])
        # 2) local line around the estimate
        lin = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, cc]
        for _ in range(2):
            sel = ok & (np.abs(mag - est) < 1.5)
            for _ in range(5):
                cf2, *_ = np.linalg.lstsq(lin(m[sel], col[sel]), mag[sel], rcond=None)
                rr = mag - lin(m, col) @ cf2
                sel &= np.abs(rr) < 3 * max(1.4826 * np.median(np.abs(rr[sel])), 0.05)
            est = float((lin(np.array([mt]), np.array([tcol["value"]])) @ cf2)[0])
        loo = []
        for k in np.where(sel)[0]:
            s2 = sel.copy()
            s2[k] = False
            cfk, *_ = np.linalg.lstsq(lin(m[s2], col[s2]), mag[s2], rcond=None)
            loo.append(mag[k] - (lin(np.array([m[k]]), np.array([col[k]])) @ cfk)[0])
        loo = np.array(loo)
        e_cal = float(np.std(loo))
        e_snr = float(1.0857 / snr * abs(cf2[1])) if snr > 0 else np.nan
        e_col = abs(float(cf2[2])) * tcol["err"]
        detected = bool(snr >= 5)
        colr = col[sel]
        # check: comparison stars of the star's own colour (+/- 0.5 mag), no colour term
        red = ok & (np.abs(mag - est) < 1.5) & (np.abs(col - tcol["value"]) < 0.5)
        one = lambda mm: np.c_[np.ones(np.size(mm)), mm]
        for _ in range(5):
            cf3, *_ = np.linalg.lstsq(one(m[red]), mag[red], rcond=None)
            r3 = mag - one(m) @ cf3
            red &= np.abs(r3) < 3 * max(1.4826 * np.median(np.abs(r3[red])), 0.05)
        est_red = float((one(np.array([mt])) @ cf3)[0])
        res[rarc] = dict(
            detected=detected, snr=round(snr, 1), mag=round(est, 2) if detected else None,
            err=round(float(np.sqrt(e_cal ** 2 + e_snr ** 2 + e_col ** 2)), 2) if detected else None,
            err_cal=round(e_cal, 3), err_snr=round(e_snr, 3), err_colour=round(e_col, 3),
            upper_limit_5sigma=round(lim5, 2), slope=round(float(cf2[1]), 3), colour_term=round(float(cf2[2]), 3),
            n_comp=int(sel.sum()), comp_colour_range=[round(float(colr.min()), 2), round(float(colr.max()), 2)],
            comp_colour_median=round(float(np.median(colr)), 2), n_comp_colour_ge_star_minus_0p3=int(
                (colr > tcol["value"] - 0.3).sum()),
            check_same_colour_comps=dict(mag=round(est_red, 2), n=int(red.sum()),
                                         scatter=round(float(np.std(r3[red])), 3)))
    # centroid of the plate image near the star, as a check that the aperture is on the star
    from photutils.centroids import centroid_2dg
    hb = int(round(4.0 / pix))
    xi, yi = int(round(xt)), int(round(yt))
    sub = img[yi - hb:yi + hb + 1, xi - hb:xi + hb + 1]
    sub = sub - np.median(img[yi - 6 * hb:yi + 6 * hb, xi - 6 * hb:xi + 6 * hb])
    dx, dy = centroid_2dg(sub)
    cen = w.pixel_to_world(xi - hb + dx, yi - hb + dy)
    off = dict(d_ra_arcsec=round(float((cen.ra.deg - RA) * np.cos(np.radians(DEC)) * 3600), 2),
               d_dec_arcsec=round(float((cen.dec.deg - DEC) * 3600), 2))
    # same check on the comparison stars within 1.5 mag: median and scatter of their offsets (DSS WCS)
    ref = np.where(good & (np.abs(mag - res[APERTURES[0]]["mag"] if res[APERTURES[0]]["mag"] else 99) < 1.5))[0][:60]
    offs = []
    for k in ref:
        xk, yk = int(round(float(x[k]))), int(round(float(y[k])))
        s2 = img[yk - hb:yk + hb + 1, xk - hb:xk + hb + 1]
        s2 = s2 - np.median(img[yk - 6 * hb:yk + 6 * hb, xk - 6 * hb:xk + 6 * hb])
        try:
            ddx, ddy = centroid_2dg(s2)
        except Exception:
            continue
        ck = w.pixel_to_world(xk - hb + ddx, yk - hb + ddy)
        offs.append(c[k].separation(ck).arcsec)
    off["comparison_offset_median_arcsec"] = round(float(np.median(offs)), 2)
    off["comparison_offset_p90_arcsec"] = round(float(np.percentile(offs, 90)), 2)
    off["offset_arcsec"] = round(float(np.hypot(off["d_ra_arcsec"], off["d_dec_arcsec"])), 2)
    res["centroid"] = off
    return res, pix


PARENT = HERE.parents[3] / "code" / "cep-ob3b-yso-j22572702"
ZTF_OID = {"g": 831109300019385, "r": 831209300011348, "i": 831309300016791}


def ztf_states():
    """ZTF DR24 yearly medians of the star (parent finding's extract): 2019 (faint) and 2025 (bright)."""
    t = Table.read(PARENT / "ztf_dr24_lightcurve.csv", format="csv")
    yr = np.floor(2018.0 + (np.asarray(t["mjd"], float) - 58119.0) / 365.25)
    out = {}
    for b, oid in ZTF_OID.items():
        sel = np.asarray(t["oid"]) == oid
        mag = np.asarray(t["mag"], float)
        med = {int(y): float(np.median(mag[sel & (yr == y)])) for y in np.unique(yr[sel])}
        out[b] = dict(yearly_median={k: round(v, 2) for k, v in med.items()},
                      faintest_year=int(max(med, key=med.get)), faintest=round(max(med.values()), 2),
                      brightest_year=int(min(med, key=med.get)), brightest=round(min(med.values()), 2))
    return out


ZTF = None


def vs_modern(band, mag, tcol):
    global ZTF
    if ZTF is None:
        ZTF = ztf_states()
    if mag is None:
        return None
    z, ps = ZTF[band], tcol[f"ps1_{band}_range"]
    return dict(minus_ztf_faintest_year=round(mag - z["faintest"], 2), minus_ztf_brightest_year=round(mag - z["brightest"], 2),
                minus_ps1_brightest=round(mag - ps["brightest"], 2), minus_ps1_faintest=round(mag - ps["faintest"], 2))


def main():
    fetch()
    tcol = target_colours()
    print("star colours from PS1 pairs:", {k: v for k, v in tcol.items() if "-" in k})
    c, mags, good = ps1_field()
    use = plates()
    out = dict(target=dict(ra=RA, dec=DEC), target_colours_ps1=tcol, apertures_arcsec=APERTURES,
               annulus_arcsec=ANNULUS, plates=[])
    rows = []
    for name, p in use.items():
        c1, c2 = p["col"]
        tc = tcol[f"{c1}-{c2}"]
        res, pix = measure_plate(name, p, c, mags, good, tc)
        t = mid_time(p["hd"])
        a = res[APERTURES[0]]
        row = dict(dss_survey=name, plate=p["label"], plate_id=p["hd"]["PLATEID"], label=p["hd"]["PLTLABEL"],
                   date_obs_header=p["hd"]["DATE-OBS"], mid_utc=t.iso[:16], mjd=round(t.mjd, 3),
                   year=round(t.decimalyear, 3), emulsion=p["hd"]["EMULSION"], filter=p["hd"]["FILTER"],
                   exposure_min=p["hd"]["EXPOSURE"], pixel_arcsec=round(pix, 3), ps1_band=p["band"],
                   colour=f"{c1}-{c2}", star_colour=tc["value"], star_colour_err=tc["err"],
                   centroid=res.pop("centroid"), **{f"ap{int(r)}": v for r, v in res.items()})
        out["plates"].append(row)
        row["vs_modern"] = vs_modern(row["ps1_band"], a["mag"], tcol)
        checks = ", ".join(f"{int(r)}\": {res[r]['mag']}" for r in APERTURES[1:])
        print(f"{p['label']:10s} {t.iso[:10]} {p['band']}: "
              + (f"{a['mag']:.2f} +/- {a['err']:.2f} (S/N {a['snr']}, cal {a['err_cal']:.2f}, colour {a['err_colour']:.2f})"
                 if a["detected"] else f"not detected (S/N {a['snr']}), > {a['upper_limit_5sigma']:.2f}")
              + f"; 5-sigma limit {a['upper_limit_5sigma']:.2f}; {a['n_comp']} comps, colours {a['comp_colour_range']}"
              f" (median {a['comp_colour_median']}), {a['n_comp_colour_ge_star_minus_0p3']} within 0.3 of the star; "
              f"colour term {a['colour_term']}; checks {checks}; same-colour comps {a['check_same_colour_comps']}; "
              f"centroid {row['centroid']}")
        rows.append([row[k] for k in ("plate", "plate_id", "mid_utc", "year", "ps1_band")]
                    + [a["mag"] if a["detected"] else np.nan, a["err"] if a["detected"] else np.nan, a["snr"], a["upper_limit_5sigma"], a["n_comp"],
                       res[3.0]["mag"] or np.nan, res[6.0]["mag"] or np.nan])
    out["ztf_states"] = ZTF
    (HERE / "plates.json").write_text(json.dumps(out, indent=1))
    Table(rows=rows, names=("plate", "plate_id", "mid_utc", "year", "ps1_band", "mag_4arcsec", "err",
                            "snr", "limit_5sigma", "n_comp", "mag_3arcsec", "mag_6arcsec")).write(
        HERE / "plates.csv", overwrite=True)


if __name__ == "__main__":
    main()
