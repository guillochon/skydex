"""Brightness of Gaia DR4 6847340813826419200 on the five DSS plates (POSS-I O and E 1954, SERC-J 1977,
SERC-ER 1992, SERC-I 1994), calibrated locally against Pan-STARRS1.

Adapted from the POSS-plate photometry of Gaia DR4 728670102601913728
(github.com/Belzedar94/gaia-dr4-728670102601913728, poss/poss_plates.py).

Method. Aperture photometry with a 4 arcsec radius (adopted) and 6 arcsec (check), background the
3-sigma-clipped median in a 30-45 arcsec annulus (the annulus avoids the G = 15.7 neighbour 22 arcsec away).
Comparison stars are PS1 DR2 point sources (PSF minus Kron i < 0.05) with no PS1 source within 15 arcsec
brighter than 4 mag fainter than themselves, within 1.5 mag of the target in the plate's PS1 band
(O and J to g, E and ER to r, I to i). A line in instrumental magnitude plus a linear PS1 colour term
(g-r, r-i or i-z) is fitted and clipped at 3 sigma. The target's error is the standard deviation of the
comparison stars' leave-one-out residuals
(dmag_err; dmag_err_nmad is the same with a normalised median absolute deviation, robust to one bad star). dmag = PS1 mean minus plate magnitude, so negative means the
star was fainter on the plate than in PS1 (2010-2014, before the 2019 fade).

Control: the same calibration is applied, star by star, to the 25 comparison stars nearest to the target
in magnitude, each left out of its own fit. Their dmag distribution shows what a constant star looks like;
target_minus_control_median removes the small offset that this calibration leaves on such stars.

Writes dss_photometry.json and dss_photometry.csv next to this script.

    uv run --no-project -q --with astropy,photutils,numpy python dss_photometry.py <dss_dir>
"""

import csv
import io
import json
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry

HERE = Path(__file__).resolve().parent
RA, DEC = 304.728528, -26.146431
ANN = (30.0, 45.0)
# DSS survey name -> (plate series, PS1 band, PS1 colour, start-or-mid clock convention)
PLATES = {
    "poss1_blue": ("POSS-I O", "g", ("g", "r"), "start_decimal"),
    "poss1_red": ("POSS-I E", "r", ("r", "i"), "start_decimal"),
    "poss2ukstu_blue": ("SERC-J", "g", ("g", "r"), "mid_hhmm"),
    "poss2ukstu_red": ("SERC-ER (AAO-SES)", "r", ("r", "i"), "mid_hhmm"),
    "poss2ukstu_ir": ("SERC-I", "i", ("i", "z"), "mid_hhmm"),
}


def ps1(dss):
    cat = Table.read(io.BytesIO((dss / "ps1_mean.csv").read_bytes()), format="csv")
    mags = {b: np.asarray(cat[f"{b}MeanPSFMag"], float) for b in "griz"}
    for b in mags:
        mags[b][mags[b] < -900] = np.nan
    kron = np.asarray(cat["iMeanKronMag"], float)
    kron[kron < -900] = np.nan
    c = SkyCoord(cat["raMean"], cat["decMean"], unit="deg")
    r = mags["r"]
    iso = np.ones(len(r), bool)
    a1, a2, _, _ = c.search_around_sky(c, 15 * u.arcsec)
    for a, b in zip(a1, a2):
        if a != b and np.isfinite(r[a]) and np.isfinite(r[b]) and r[b] < r[a] + 4.0:
            iso[a] = False
    return c, mags, (mags["i"] - kron) < 0.05, iso


def mid_mjd(h, rule):
    d = h["DATE-OBS"]
    hh, mm = int(d[11:13]), int(d[14:16])
    day = Time(d[:10]).mjd
    if rule == "start_decimal":
        return day + (hh + mm / 100) / 24 + float(h["EXPOSURE"]) / 2 / 1440
    return day + (hh + mm / 60) / 24


def instrumental(img, w, c, rarc):
    x, y = w.world_to_pixel(c)
    pix = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
    edge = ANN[1] / pix + 2
    inside = (x > edge) & (y > edge) & (x < img.shape[1] - edge) & (y < img.shape[0] - edge)
    pos = np.c_[x, y]
    ap, an = CircularAperture(pos, rarc / pix), CircularAnnulus(pos, ANN[0] / pix, ANN[1] / pix)
    bkg = np.full(len(pos), np.nan)
    for k, mk in enumerate(an.to_mask()):
        if not inside[k]:
            continue
        v = mk.multiply(img)
        if v is not None:
            bkg[k] = sigma_clipped_stats(v[mk.data > 0], sigma=3)[1]
    flux = np.asarray(aperture_photometry(img, ap)["aperture_sum"]) - bkg * ap.area
    with np.errstate(invalid="ignore", divide="ignore"):
        m = -2.5 * np.log10(flux)
    return m, inside & np.isfinite(m), pix


def fit(m, mag, col, sel):
    design = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, cc]
    sel = sel.copy()
    for _ in range(6):
        coef, *_ = np.linalg.lstsq(design(m[sel], col[sel]), mag[sel], rcond=None)
        res = mag - design(m, col) @ coef
        new = sel & (np.abs(res) < 3 * max(1.4826 * np.median(np.abs(res[sel])), 0.03))
        if (new == sel).all():
            break
        sel = new
    return coef, sel, design


def calibrate(m, mag, col, good, k, ref_mag):
    """Plate magnitude of source k, calibrated on the other good sources within 1.5 mag of ref_mag."""
    sel = good & (np.abs(mag - ref_mag) < 1.5)
    sel[k] = False
    coef, sel, design = fit(m, mag, col, sel)
    return float((design(np.array([m[k]]), np.array([col[k]])) @ coef)[0]), coef, sel, design


def main():
    dss = Path(sys.argv[1])
    c, mags, star, iso = ps1(dss)
    it = int(np.argmin(c.separation(SkyCoord(RA, DEC, unit="deg"))))
    # keep sources that can be comparison stars (or the target); isolation was judged on the full catalogue
    keep = (np.isfinite(mags["r"]) & (mags["r"] < 20.0)) | (np.arange(len(c)) == it)
    c, mags, star, iso = c[keep], {b: v[keep] for b, v in mags.items()}, star[keep], iso[keep]
    it = int(np.argmin(c.separation(SkyCoord(RA, DEC, unit="deg"))))
    sep_t = float(c[it].separation(SkyCoord(RA, DEC, unit="deg")).arcsec)
    neigh = c.separation(c[it]).arcsec
    near = [dict(sep_arcsec=round(float(neigh[k]), 1), g=round(float(mags["g"][k]), 2),
                 r=round(float(mags["r"][k]), 2)) for k in np.argsort(neigh) if 0 < neigh[k] < 45 and mags["r"][k] < 20]
    out = dict(target_ps1={b: round(float(mags[b][it]), 3) for b in "griz"}, target_ps1_sep_arcsec=round(sep_t, 2),
               ps1_neighbours_within_45arcsec=near, plates={})
    print("PS1 target", out["target_ps1"], f"sep {sep_t:.2f}\"; neighbours <45\":", near)
    rows = []
    for name, (series, band, (c1, c2), rule) in PLATES.items():
        h = fits.open(dss / f"{name}.fits")[0]
        img, w = h.data.astype(float), WCS(h.header)
        mag, col = mags[band], mags[c1] - mags[c2]
        res = {}
        for rarc in (4.0, 6.0):
            m, ok, pix = instrumental(img, w, c, rarc)
            good = ok & iso & star & np.isfinite(mag) & np.isfinite(col)
            good_t = good.copy()
            good_t[it] = False
            pm, coef, sel, design = calibrate(m, mag, col, good_t, it, mag[it])
            # leave-one-out residuals of the comparison stars
            loo = []
            for k in np.where(sel)[0]:
                pk, *_ = calibrate(m, mag, col, good_t, k, mag[it])
                loo.append(mag[k] - pk)
            loo = np.array(loo)
            res[rarc] = dict(plate_mag=round(pm, 3), dmag=round(float(mag[it] - pm), 3),
                             dmag_err=round(float(np.std(loo)), 3),
                             dmag_err_nmad=round(float(1.4826 * np.median(np.abs(loo - np.median(loo)))), 3),
                             n_comp=int(sel.sum()),
                             slope=round(float(coef[1]), 3), colour_coef=round(float(coef[2]), 3),
                             loo_min=round(float(loo.min()), 3), loo_max=round(float(loo.max()), 3),
                             frac_comp_fainter_than_target=round(float(np.mean(loo < mag[it] - pm)), 3))
        # peak of the target relative to the plate's brightest pixel (saturation check)
        x, y = w.world_to_pixel(c[it])
        yi, xi = int(round(float(y))), int(round(float(x)))
        peak = float(img[yi - 2:yi + 3, xi - 2:xi + 3].max())
        a = res[4.0]
        mjd = mid_mjd(h.header, rule)
        d = dict(series=series, plate=str(h.header.get("PLATEID", "")).strip(), date_obs=h.header["DATE-OBS"],
                 mjd_mid=round(mjd, 4), year=round(float(Time(mjd, format="mjd").decimalyear), 4),
                 emulsion=str(h.header.get("EMULSION", "")).strip(), filter=str(h.header.get("FILTER", "")).strip(),
                 exposure_min=float(h.header.get("EXPOSURE", np.nan)), ps1_band=band, colour=f"{c1}-{c2}",
                 ps1_target_mag=round(float(mag[it]), 3), pixel_arcsec=round(pix, 3),
                 peak_over_plate_max=round(peak / float(np.nanmax(img)), 3),
                 aperture_4arcsec=res[4.0], aperture_6arcsec=res[6.0])
        out["plates"][name] = d
        rows.append(dict(series=series, plate=d["plate"], date_obs=d["date_obs"], mjd_mid=d["mjd_mid"],
                         year=d["year"], ps1_band=band, ps1_mag=d["ps1_target_mag"], plate_mag=a["plate_mag"],
                         dmag=a["dmag"], dmag_err=a["dmag_err"], n_comp=a["n_comp"],
                         dmag_6arcsec=res[6.0]["dmag"], dmag_err_6arcsec=res[6.0]["dmag_err"]))
        print(f"{series:18s} {d['date_obs'][:10]} plate {d['plate']:5s} {band}: plate {a['plate_mag']:.2f} vs PS1 "
              f"{mag[it]:.2f} -> dmag {a['dmag']:+.3f} +/- {a['dmag_err']:.3f} ({a['n_comp']} comps, LOO range "
              f"{a['loo_min']:+.2f}..{a['loo_max']:+.2f}); 6\": {res[6.0]['dmag']:+.3f} +/- {res[6.0]['dmag_err']:.3f}; "
              f"peak/max {d['peak_over_plate_max']:.2f}; pix {pix:.2f}\"")

        # Control: the 25 comparison-quality stars closest in magnitude, each calibrated without itself.
        m, ok, _ = instrumental(img, w, c, 4.0)
        good = ok & iso & star & np.isfinite(mag) & np.isfinite(col)
        good[it] = False
        cand = np.where(good & (np.abs(mag - mag[it]) < 0.75))[0]
        cand = cand[np.argsort(np.abs(mag[cand] - mag[it]))][:25]
        ctrl = []
        for k in cand:
            pk, *_ = calibrate(m, mag, col, good, k, mag[it])
            ctrl.append(mag[k] - pk)
        ctrl = np.array(ctrl)
        d["control_4arcsec"] = dict(n=int(len(ctrl)), median=round(float(np.median(ctrl)), 3),
                                    sd=round(float(np.std(ctrl)), 3), min=round(float(ctrl.min()), 3),
                                    max=round(float(ctrl.max()), 3),
                                    n_fainter_than_minus_0p5=int((ctrl < -0.5).sum()))
        d["target_minus_control_median"] = round(float(res[4.0]["dmag"] - np.median(ctrl)), 3)
        rows[-1]["control_median"] = d["control_4arcsec"]["median"]
        rows[-1]["control_sd"] = d["control_4arcsec"]["sd"]
        rows[-1]["target_minus_control_median"] = d["target_minus_control_median"]
        print(f"   control: {len(ctrl)} stars, dmag median {np.median(ctrl):+.3f}, sd {np.std(ctrl):.3f}, "
              f"range {ctrl.min():+.2f}..{ctrl.max():+.2f}")

    (HERE / "dss_photometry.json").write_text(json.dumps(out, indent=1))
    with open(HERE / "dss_photometry.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
