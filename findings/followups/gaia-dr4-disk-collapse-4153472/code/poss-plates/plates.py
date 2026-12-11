"""Brightness of Gaia DR4 2010421002384153472 on the POSS-I, Quick-V and POSS-II plates (1954-1997).

Inputs: the DSS cutouts, the PS1 DR2 mean catalogue and the Gaia DR4 field in dss/ (fetch.py), and the
parent finding's PS1 DR2, Gaia DR4 epoch and ZTF tables (findings/code/gaia-dr4-disk-collapse-4153472/).

Method.
1. Plates. One measurement per distinct plate (PLATEID and date). The GSC phase-2 products repeat the
   Quick-V and POSS-II F plates.
2. Positions. PS1 positions are mapped onto each plate with the DSS WCS, corrected by an affine fit to
   the centroids of bright isolated PS1 stars within 5 arcmin of the target.
3. Photometry. The target has a Gaia DR4 neighbour 6.74 arcsec away that is 0.65 mag fainter in G.
   Each star is therefore measured by a joint fit inside a box of half-width 9 arcsec: a sky plane plus
   one circular Gaussian per PS1 source in the box (and within 4 arcsec outside it) that is no more than
   3.5 mag fainter than the star, all at their fixed PS1 positions with one free common shift
   (<= 0.6 arcsec), one free common width and free amplitudes. The instrumental magnitude is
   -2.5 log10(amplitude * width^2). The same fit is applied to every comparison star.
4. Calibration. Comparison stars: PS1 sources within 5 arcmin, nDetections >= 5, PSF-Kron i < 0.05,
   with good g, r, i (and z for the N plate), within 1.5 mag of the target's bright magnitude in the
   plate's PS1 band and with no PS1 source within 4 arcsec brighter than 1 mag fainter than the star.
   A line in instrumental magnitude plus a linear colour term is fitted, clipped at 3 sigma.
   The error is the scatter of the comparison stars' leave-one-out residuals.
   Bands: O and J -> PS1 g (colour g-r); E and F -> r (r-i); Quick V -> r (g-r); N -> i (i-z).
5. Controls. The 6.74 arcsec neighbour (Gaia DR4 2010421002384152192, non-variable) is measured in the
   same joint fit and compared with its PS1 mean. Further checks: a 3 arcsec aperture without deblending,
   a calibration on comparison stars within 0.5 mag of the target's colour, the mean residual of comparison
   stars within 0.4 mag of the target's colour, and the target's colour shifted by -0.15 mag.
   The target's colour is its PS1 mean colour (g-r 1.90, r-i 0.77, i-z 0.53).
6. References. The quiescent (post-2018) level in g, r and i is computed by quiescent() from Gaia DR4 and
   ZTF (see there). The dipping state is the PS1 DR2 single epochs of 2010-2014 from the parent finding,
   and the Gaia DR4 epochs before 2017.0 (dip duty cycle).

Writes plates.json and plates.csv. Run from this folder:
    uv run --no-project -q --with numpy,scipy,astropy,photutils python plates.py
"""
import csv
import io
import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from scipy.optimize import least_squares

try:
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass

HERE = Path(__file__).resolve().parent
DSS = HERE / "dss"
PARENT = HERE.parents[3] / "code" / "gaia-dr4-disk-collapse-4153472"
RA, DEC = 348.636351, 58.532903
NB_RA, NB_DEC = 348.6394426900393, 58.53195195975022  # Gaia DR4 2010421002384152192, 6.74"
SURVEYS = {  # DSS name -> (plate series, PS1 band, colour)
    "poss1_blue": ("POSS-I O", "g", ("g", "r")),
    "poss1_red": ("POSS-I E", "r", ("r", "i")),
    "quickv": ("Quick V", "r", ("g", "r")),
    "poss2ukstu_ir": ("POSS-II N", "i", ("i", "z")),
    "poss2ukstu_red": ("POSS-II F", "r", ("r", "i")),
    "poss2ukstu_blue": ("POSS-II J", "g", ("g", "r")),
    "phase2_gsc1": (None, None, None),
    "phase2_gsc2": (None, None, None),
}
BOX = 9.0       # arcsec, half-width of the fitting box
DM_MODEL = 3.5  # model sources down to this many mag fainter than the measured star
COMP_DM = 1.5
COMP_RAD = 5.0  # arcmin
N_COMP_MAX = 150  # nearest comparison candidates fitted per plate


def header(name):
    h = fits.getheader(DSS / f"{name}.fits")
    return dict(survey=str(h.get("SURVEY", "")).strip(), plate=str(h.get("PLATEID", "")).strip(),
                date_obs=str(h.get("DATE-OBS", "")).strip(), exposure_min=float(h.get("EXPOSURE", np.nan)),
                emulsion=str(h.get("EMULSION", "")).strip(), filter=str(h.get("FILTER", "")).strip())


def plate_mjd(hd):
    """Mid-exposure MJD. POSS-I: clock = start in decimal hours; others: clock = hh:mm, taken as given."""
    date, clock = hd["date_obs"][:10], hd["date_obs"][11:16]
    hh, mm = (int(x) for x in clock.split(":"))
    t0 = Time(date, scale="utc").mjd
    if hd["survey"].startswith("POSSI-"):
        return t0 + (hh + mm / 100) / 24 + hd["exposure_min"] / 2 / 1440
    return t0 + (hh + mm / 60) / 24


def plates():
    seen, out = set(), {}
    for name, (series, band, col) in SURVEYS.items():
        if not (DSS / f"{name}.fits").exists():
            continue
        hd = header(name)
        key = (hd["plate"], hd["date_obs"][:10])
        print(f"{name:16s} {hd['survey']:9s} plate {hd['plate']:5s} {hd['date_obs']:20s} "
              f"{hd['exposure_min']:5.0f} min {hd['emulsion']} {hd['filter']}")
        if series is None or key in seen:
            continue
        seen.add(key)
        out[name] = (series, band, col)
    return dict(sorted(out.items(), key=lambda kv: plate_mjd(header(kv[0]))))


def ps1():
    cat = Table.read(io.BytesIO((DSS / "ps1_mean.csv").read_bytes()), format="csv")
    mags = {}
    for b in "griz":
        m = np.asarray(cat[f"{b}MeanPSFMag"], float)
        m[m < -900] = np.nan
        mags[b] = m
    kron = np.asarray(cat["iMeanKronMag"], float)
    kron[kron < -900] = np.nan
    c = SkyCoord(cat["raMean"], cat["decMean"], unit="deg")
    return c, mags, np.asarray(cat["nDetections"], int), (mags["i"] - kron) < 0.05


def ref_states():
    """Bright and faintest PS1 DR2 single-epoch magnitudes of the target (parent finding's table)."""
    rows = list(csv.DictReader(open(PARENT / "ps1_dr2_phot.csv")))
    out = {}
    for b in "griz":
        m = np.array([float(r["mag"]) for r in rows if r["band"] == b])
        if m.size:
            out[b] = dict(n=int(m.size), bright=round(float(m.min()), 3), median=round(float(np.median(m)), 3),
                          faintest=round(float(m.max()), 3))
    return out


def quiescent(c, mags):
    """Quiescent (post-2018) target magnitudes in the PS1 bands, two ways.

    Gaia route: median Gaia DR4 epoch G after MJD 58119 (2018.0), plus m_PS1 - G as a quadratic in PS1 g-r fitted
    to Gaia DR4 field stars within 5 arcmin (15 < G < 19.5, not flagged VARIABLE, 0.8 < g-r < 2.8), evaluated at
    the target's colour g-r = 1.80 +/- 0.10 (ZTF quiescent zg-zr = 1.71, PS1 mean g-r = 1.90).
    ZTF route: median ZTF DR23 magnitude after MJD 58119 in zg, zr and zi (parent finding's table), taken as
    PS1 g, r, i. Adopted: the mean of the two; error: half their difference (at least 0.05 mag), combined with
    the colour error."""
    ep = list(csv.DictReader(open(PARENT / "gaia_dr4_epoch_phot.csv")))
    gq = float(np.median([float(r["g_mag"]) for r in ep if float(r["mjd"]) > 58119]))
    g = Table.read(DSS / "gaia_field.csv")
    cg = SkyCoord(g["ra"], g["dec"], unit="deg")
    idx, d, _ = cg.match_to_catalog_sky(c)
    G = np.asarray(g["gmag"], float)
    col = (mags["g"] - mags["r"])[idx]
    ok = (d.arcsec < 0.7) & (G > 15) & (G < 19.5) & (np.asarray(g["phot_variable_flag"]).astype(str) != "VARIABLE")
    ok &= cg.separation(SkyCoord(RA, DEC, unit="deg")).arcsec > 2
    zt = list(csv.DictReader(open(PARENT / "ztf_clean_phot.csv")))
    out = dict(gaia_g_quiescent=round(gq, 3), colour_g_r=1.80, colour_g_r_err=0.10)
    # dip duty cycle in the dipping era: Gaia DR4 epochs before 2017.0 (MJD 57754) fainter than quiescent
    early = np.array([float(r["g_mag"]) for r in ep if float(r["mjd"]) < 57754]) - gq
    out["gaia_dipping_era_epochs"] = int(early.size)
    out["gaia_dipping_era_fraction_fainter"] = {f"{t:.1f}": round(float((early > t).mean()), 3) for t in (0.3, 0.5, 1.0)}
    out["gaia_dipping_era_median_offset"] = round(float(np.median(early)), 3)
    for b, zf in (("g", "zg"), ("r", "zr"), ("i", "zi")):
        y = mags[b][idx] - G
        s = ok & np.isfinite(y) & np.isfinite(col) & (col > 0.8) & (col < 2.8)
        for _ in range(5):
            cf = np.polyfit(col[s], y[s], 2)
            res = y - np.polyval(cf, col)
            s &= np.abs(res) < 3 * 1.4826 * np.median(np.abs(res[s]))
        gr = gq + np.polyval(cf, 1.80)
        dcol = abs(np.polyval(cf, 1.90) - np.polyval(cf, 1.70)) / 2
        zm = float(np.median([float(r["mag"]) for r in zt if r["flt"] == zf and float(r["mjd"]) > 58119]))
        adopt = (gr + zm) / 2
        err = float(np.hypot(max(abs(gr - zm) / 2, 0.05), dcol))
        out[b] = dict(gaia_route=round(float(gr), 3), gaia_route_n=int(s.sum()),
                      gaia_route_rms=round(float(np.std(res[s])), 3), ztf_route=round(zm, 3),
                      adopted=round(float(adopt), 3), adopted_err=round(err, 3))
    return out


def gauss_model(p, xx, yy, x0, y0, nsrc):
    sky0, sx, sy, dx, dy, sig = p[:6]
    amp = p[6:6 + nsrc]
    m = sky0 + sx * (xx - xx.mean()) + sy * (yy - yy.mean())
    g = np.exp(-((xx[..., None] - x0 - dx) ** 2 + (yy[..., None] - y0 - dy) ** 2) / (2 * sig ** 2))
    return m + g @ amp


def fit_star(img, x, y, k, bandmag, pix):
    """Joint Gaussian fit around source k. Returns (instrumental mag, width px, amplitudes dict) or None."""
    h = int(round(BOX / pix))
    xi, yi = int(round(x[k])), int(round(y[k]))
    if xi - h < 0 or yi - h < 0 or xi + h + 1 > img.shape[1] or yi + h + 1 > img.shape[0]:
        return None
    sub = img[yi - h:yi + h + 1, xi - h:xi + h + 1]
    yy, xx = np.mgrid[yi - h:yi + h + 1, xi - h:xi + h + 1]
    lim = (BOX + 4) / pix
    mk = bandmag[k]
    inc = np.where((np.abs(x - x[k]) < lim) & (np.abs(y - y[k]) < lim)
                   & (np.nan_to_num(bandmag, nan=99) < mk + DM_MODEL))[0]
    inc = np.r_[k, inc[inc != k]]
    n = inc.size
    sky = float(np.percentile(sub, 20))
    peak = np.array([max(float(img[int(round(y[j])), int(round(x[j]))]) - sky, 1.0)
                     if 0 <= int(round(y[j])) < img.shape[0] and 0 <= int(round(x[j])) < img.shape[1] else 1.0
                     for j in inc])
    s0 = 1.2 / pix
    p0 = np.r_[sky, 0, 0, 0, 0, s0, peak]
    lo = np.r_[-np.inf, -np.inf, -np.inf, -0.6 / pix, -0.6 / pix, 0.4 / pix, np.zeros(n)]
    hi = np.r_[np.inf, np.inf, np.inf, 0.6 / pix, 0.6 / pix, 4.0 / pix, np.full(n, np.inf)]
    p0 = np.clip(p0, lo + 1e-6, hi - 1e-6)
    res = least_squares(lambda p: (gauss_model(p, xx, yy, x[inc], y[inc], n) - sub).ravel(), p0,
                        bounds=(lo, hi), x_scale="jac")
    a, sig = res.x[6], res.x[5]
    if a <= 0:
        return None
    J = res.jac
    dof = max(1, J.shape[0] - J.shape[1])
    try:
        cov = np.linalg.pinv(J.T @ J) * (2 * res.cost / dof)
        snr = float(a / np.sqrt(cov[6, 6]))
    except np.linalg.LinAlgError:
        snr = np.nan
    return -2.5 * np.log10(a * sig ** 2), float(sig * pix), snr


def refine_positions(img, w, c, mags, nd, pix):
    """Affine correction from DSS WCS pixel positions to measured centroids of bright isolated stars."""
    x, y = w.world_to_pixel(c)
    x, y = np.asarray(x), np.asarray(y)
    r = mags["r"]
    t = SkyCoord(RA, DEC, unit="deg")
    near = c.separation(t).arcmin < COMP_RAD
    iso = np.ones(len(r), bool)
    a1, a2, _, _ = c.search_around_sky(c, 10 * u.arcsec)
    for a, b in zip(a1, a2):
        if a != b and np.nan_to_num(r[b], nan=99) < np.nan_to_num(r[a], nan=99) + 3:
            iso[a] = False
    use = np.where(near & iso & (nd >= 5) & (r > 13.5) & (r < 17.5))[0]
    hb = max(3, int(round(3.0 / pix)))
    mx, my = [], []
    for k in use:
        xi, yi = int(round(x[k])), int(round(y[k]))
        if xi < 4 * hb or yi < 4 * hb or xi > img.shape[1] - 4 * hb or yi > img.shape[0] - 4 * hb:
            mx.append(np.nan); my.append(np.nan); continue
        sub = img[yi - hb:yi + hb + 1, xi - hb:xi + hb + 1].astype(float)
        sub = sub - np.median(img[yi - 4 * hb:yi + 4 * hb, xi - 4 * hb:xi + 4 * hb])
        sub = np.clip(sub, 0, None)
        if sub.sum() <= 0:
            mx.append(np.nan); my.append(np.nan); continue
        gy, gx = np.mgrid[-hb:hb + 1, -hb:hb + 1]
        mx.append(xi + (gx * sub).sum() / sub.sum()); my.append(yi + (gy * sub).sum() / sub.sum())
    mx, my = np.array(mx), np.array(my)
    ok = np.isfinite(mx) & (np.hypot(mx - x[use], my - y[use]) < 3 / pix)
    A = np.c_[np.ones(len(use)), x[use], y[use]]
    for _ in range(4):
        cx, *_ = np.linalg.lstsq(A[ok], mx[ok], rcond=None)
        cy, *_ = np.linalg.lstsq(A[ok], my[ok], rcond=None)
        rr = np.hypot(A @ cx - mx, A @ cy - my)
        ok &= rr < 3 * max(1.4826 * np.median(rr[ok]), 0.2)
    B = np.c_[np.ones(len(x)), x, y]
    return B @ cx, B @ cy, int(ok.sum()), float(np.median(rr[ok]) * pix)


def aperture_mag(img, xs, ys, pix, rad=3.0, ann=(9.0, 15.0)):
    pos = np.c_[xs, ys]
    ap, an = CircularAperture(pos, rad / pix), CircularAnnulus(pos, ann[0] / pix, ann[1] / pix)
    bkg = []
    for mk in an.to_mask():
        v = mk.multiply(img)
        bkg.append(np.nan if v is None else np.median(v[mk.data > 0]))
    f = np.asarray(aperture_photometry(img, ap)["aperture_sum"]) - np.array(bkg) * ap.area
    return -2.5 * np.log10(np.clip(f, 1e-3, None))


def calibrate(inst, mag, col, sel):
    design = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, cc]
    sel = sel.copy()
    for _ in range(6):
        coef, *_ = np.linalg.lstsq(design(inst[sel], col[sel]), mag[sel], rcond=None)
        res = mag - design(inst, col) @ coef
        sel &= np.abs(res) < 3 * max(1.4826 * np.median(np.abs(res[sel])), 0.03)
    loo = []
    for kk in np.where(sel)[0]:
        s2 = sel.copy()
        s2[kk] = False
        cf, *_ = np.linalg.lstsq(design(inst[s2], col[s2]), mag[s2], rcond=None)
        loo.append(mag[kk] - (design(np.array([inst[kk]]), np.array([col[kk]])) @ cf)[0])
    return coef, sel, np.array(loo), (lambda m_, c_: float((design(np.array([m_]), np.array([c_])) @ coef)[0]))


def main():
    use = plates()
    c, mags, nd, star = ps1()
    t = SkyCoord(RA, DEC, unit="deg")
    sep = c.separation(t).arcsec
    it = int(np.argmin(sep))
    inb = int(np.argmin(c.separation(SkyCoord(NB_RA, NB_DEC, unit="deg")).arcsec))
    refs = ref_states()
    quiet = quiescent(c, mags)
    print("quiescent:", quiet)
    A4, B4, _, _ = c.search_around_sky(c, 4 * u.arcsec)
    tcol = {k: float(mags[k][it]) for k in "griz"}
    print(f"PS1 target match {sep[it]:.2f}\" mean g r i z = " + " ".join(f"{tcol[b]:.2f}" for b in "griz")
          + f", neighbour match {c[inb].separation(SkyCoord(NB_RA, NB_DEC, unit='deg')).arcsec:.2f}\" "
          + " ".join(f"{mags[b][inb]:.2f}" for b in "griz"))
    print("PS1 single-epoch states:", refs)
    # PS1 sources within 4" of the target or neighbour
    close = [dict(sep_arcsec=round(float(sep[j]), 2), **{b: round(float(mags[b][j]), 2) for b in "griz"})
             for j in np.argsort(sep) if sep[j] < 12 and j != it]
    out = dict(target=dict(ra=RA, dec=DEC, ps1_sep_arcsec=round(float(sep[it]), 2),
                           ps1_mean={b: round(tcol[b], 3) for b in "griz"}, ps1_single_epoch=refs,
                           quiescent=quiet,
                           ps1_sources_within_12arcsec=close),
               neighbour=dict(gaia_dr4="2010421002384152192", ps1_mean={b: round(float(mags[b][inb]), 3)
                                                                         for b in "griz"}),
               plates=[])
    rows = []
    for name, (series, band, (c1, c2)) in use.items():
        hd = header(name)
        hdu = fits.open(DSS / f"{name}.fits")[0]
        img, w = hdu.data.astype(float), WCS(hdu.header)
        pix = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
        x, y, nref, rms = refine_positions(img, w, c, mags, nd, pix)
        bm = mags[band]
        # bright-state target magnitude in this band sets the comparison window
        tref = refs[band]["bright"]
        tcolour = tcol[c1] - tcol[c2]
        col = mags[c1] - mags[c2]
        nbr_bright = np.zeros(len(bm), bool)
        for a, b in zip(A4, B4):
            if a != b and np.nan_to_num(bm[b], nan=99) < np.nan_to_num(bm[a], nan=99) + 1.0:
                nbr_bright[a] = True
        cand = (sep / 60 < COMP_RAD) & (nd >= 5) & star & np.isfinite(bm) & np.isfinite(col) \
            & np.isfinite(mags["i"]) & (np.abs(bm - tref) < COMP_DM) & ~nbr_bright
        cand[[it, inb]] = False
        ci = np.where(cand)[0]
        cand[ci[np.argsort(sep[ci])[N_COMP_MAX:]]] = False
        inst = np.full(len(bm), np.nan)
        width = np.full(len(bm), np.nan)
        snr = np.full(len(bm), np.nan)
        for k in np.where(cand)[0]:
            r = fit_star(img, x, y, k, bm, pix)
            if r is not None:
                inst[k], width[k], snr[k] = r
        # target: magnitude used for model inclusion is its bright reference
        bm_t = bm.copy()
        bm_t[it] = tref
        rt = fit_star(img, x, y, it, bm_t, pix)
        rn = fit_star(img, x, y, inb, bm_t, pix)
        sel = cand & np.isfinite(inst)
        coef, sel, loo, f = calibrate(inst, bm, col, sel)
        err = float(np.std(loo))
        m_t = f(rt[0], tcolour)
        m_t_bluer = f(rt[0], tcolour - 0.15)
        # comparison stars of the target's colour: mean leave-one-out residual (bias check for red stars)
        cs = np.where(sel)[0]
        red = np.abs(col[cs] - tcolour) < 0.4
        # calibration restricted to comparison stars within 0.5 mag of the target's colour
        selc = cand & np.isfinite(inst) & (np.abs(col - tcolour) < 0.5)
        if selc.sum() >= 8:
            _, selc, looc, fc = calibrate(inst, bm, col, selc)
            m_t_colour = fc(rt[0], tcolour)
        else:
            looc, m_t_colour = np.array([np.nan]), np.nan
        q = quiet[band]["adopted"] if band in quiet else np.nan
        qe = quiet[band]["adopted_err"] if band in quiet else np.nan
        m_n = f(rn[0], float(col[inb]))
        # the neighbour's flux from the target's own joint fit
        # aperture check (no deblending)
        ap = aperture_mag(img, x, y, pix)
        sela = cand & np.isfinite(ap)
        _, sela, looa, fa = calibrate(ap, bm, col, sela)
        m_t_ap = fa(ap[it], tcolour)
        mjd = plate_mjd(hd)
        rec = dict(dss=name, series=series, **hd, mjd_mid=round(mjd, 4), year=round(float(Time(mjd, format="mjd").decimalyear), 3),
                   pixel_arcsec=round(pix, 3), wcs_refs=nref, wcs_rms_arcsec=round(rms, 2), ps1_band=band,
                   colour=f"{c1}-{c2}", target_colour=round(tcolour, 3),
                   n_comp=int(sel.sum()), colour_term=round(float(coef[2]), 3), slope=round(float(coef[1]), 3),
                   comp_loo_rms=round(err, 3), comp_fwhm_arcsec=round(float(np.nanmedian(width[sel]) * 2.355), 2),
                   target_fwhm_arcsec=round(rt[1] * 2.355, 2),
                   target_mag=round(m_t, 3), target_mag_err=round(err, 3), target_fit_snr=round(rt[2], 1),
                   comp_snr_median=round(float(np.nanmedian(snr[sel])), 1),
                   quiescent_mag=q, quiescent_err=qe,
                   target_minus_quiescent=round(m_t - q, 3),
                   target_minus_quiescent_err=round(float(np.hypot(err, qe)), 3),
                   ps1_2010_2014_range=[refs[band]["bright"], refs[band]["faintest"]],
                   check_colour_minus_0p15=round(m_t_bluer, 3),
                   check_colour_matched_comps=dict(n=int(selc.sum()), mag=round(float(m_t_colour), 3),
                                                   loo_rms=round(float(np.std(looc)), 3)),
                   check_red_comps=dict(n=int(red.sum()),
                                        mean_loo_resid=round(float(np.mean(loo[red])), 3) if red.any() else None),
                   target_minus_bright=round(m_t - tref, 3),
                   target_minus_faintest=round(m_t - refs[band]["faintest"], 3),
                   n_comp_fainter_resid=int((loo > (m_t - tref)).sum()),
                   neighbour_mag=round(m_n, 3), neighbour_minus_ps1=round(m_n - float(bm[inb]), 3),
                   check_aperture3_target_mag=round(m_t_ap, 3), check_aperture3_rms=round(float(np.std(looa)), 3))
        out["plates"].append(rec)
        rows.append(rec)
        print(f"{series:10s} {hd['date_obs'][:10]} plate {hd['plate']:5s} {band}: target {m_t:.2f} +/- {err:.2f} "
              f"S/N {rt[2]:.0f} (comps {np.nanmedian(snr[sel]):.0f}); quiescent {q:.2f}+/-{qe:.2f}: {m_t - q:+.2f}; "
              f"colour-matched comps ({selc.sum()}) {m_t_colour:.2f} rms {np.std(looc):.2f}; "
              f"red comps ({red.sum()}) mean resid {np.mean(loo[red]) if red.any() else np.nan:+.2f}; "
              f"colour-0.15 {m_t_bluer:.2f}")
        print(f"           "
              f"(bright {tref:.2f}: {m_t - tref:+.2f}; faintest PS1 {refs[band]['faintest']:.2f}); "
              f"neighbour {m_n:.2f} vs PS1 {bm[inb]:.2f} ({m_n - bm[inb]:+.2f}); 3\" ap {m_t_ap:.2f}; "
              f"{sel.sum()} comps, colour term {coef[2]:+.2f}, FWHM comp {np.nanmedian(width[sel]) * 2.355:.1f}\" "
              f"target {rt[1] * 2.355:.1f}\"; WCS {nref} refs rms {rms:.2f}\"")
    (HERE / "plates.json").write_text(json.dumps(out, indent=1))
    keys = ["series", "plate", "date_obs", "mjd_mid", "year", "exposure_min", "emulsion", "filter", "ps1_band",
            "target_mag", "target_mag_err", "target_fit_snr", "quiescent_mag", "quiescent_err",
            "target_minus_quiescent", "target_minus_quiescent_err",
            "target_minus_bright", "target_minus_faintest", "n_comp",
            "neighbour_mag", "neighbour_minus_ps1", "check_aperture3_target_mag", "target_fwhm_arcsec",
            "comp_fwhm_arcsec"]
    with open(HERE / "plates.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, keys, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
