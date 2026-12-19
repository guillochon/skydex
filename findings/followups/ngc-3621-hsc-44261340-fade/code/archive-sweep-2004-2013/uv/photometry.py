"""GALEX FUV/NUV forced photometry at HSC 44261340 (NGC 3621).

Inputs: data/ (downloaded by download.py from MAST GR6/7):
  NGA_NGC3621 coadd (9 visits, 2005-02-21 .. 2008-01-23), 9 visit-level images
  (NGA_NGC3621_0002..0010) and AIS_455 sg75 (2007-02-02, 110 s).
Products: results.json, visits.csv, galex_figure.png

Method
------
* Images: -int (cps/pix, background NOT subtracted), -skybg (pipeline sky), -rrhr
  (effective exposure per pixel). Net = int - skybg.
* Aperture r = 6" (4 px, = mcat APER_4), aperture correction to total from
  Morrissey et al. 2007 Table 1 (FUV 0.15, NUV 0.12 mag); checked against psf_eq.
* Zero points (AB): FUV 18.82, NUV 20.08 (Morrissey et al. 2007).
* "Excess above local light": aperture flux minus local annulus (9"-15") median
  surface brightness x area. The noise on that statistic in a crowded disk is
  dominated by structure (confusion), so sigma is measured empirically from the
  same statistic at many random disk positions with similar local surface
  brightness.
* Variability: per-visit forced aperture flux at the target and at comparison
  apertures (random disk positions, same radius). Per-visit flux scale corrected
  with the median comparison ratio. Excess per visit = visit flux - coadd flux at
  same position; its noise = Poisson (from counts) and empirically from the
  comparison apertures' (visit - coadd) scatter.
"""
import glob, json, os
import numpy as np
import psutil
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
T = SkyCoord(169.553735, -32.828286, unit="deg")
GAL = SkyCoord(169.5688, -32.8140, unit="deg")   # NGC 3621 nucleus (approx.)
MU, EBV = 29.11, 0.071
A = {"FUV": 0.57, "NUV": 0.58}
ZP = {"FUV": 18.82, "NUV": 20.08}
APCOR = {"FUV": 0.15, "NUV": 0.12}            # Morrissey+07, r = 6.0"
PIX = 1.5
R_AP = 6.0 / PIX                              # 4 px
R_IN, R_OUT = 9.0 / PIX, 15.0 / PIX
BANDS = {"FUV": "fd", "NUV": "nd"}
WIN = (Time(2004.4, format="decimalyear"), Time(2013.0, format="decimalyear"))

rng = np.random.default_rng(42)


def load(base, b):
    f = lambda k: os.path.join(D, f"{base}-{b}-{k}.fits.gz")
    h = fits.getheader(f("int"))
    im = fits.getdata(f("int")).astype(float)
    sky = fits.getdata(f("skybg")).astype(float)
    rr = fits.getdata(f("rrhr")).astype(float)
    return h, WCS(h), im, sky, rr


def ap_stats(net, rr, x, y, r=R_AP, rin=R_IN, rout=R_OUT, cut=12):
    """Aperture sum (cps), Poisson var, annulus median SB (cps/pix), n pixels."""
    x, y = float(x), float(y); xi, yi = int(round(x)), int(round(y))
    sl = (slice(yi - cut, yi + cut + 1), slice(xi - cut, xi + cut + 1))
    n, rrs = net[sl], rr[sl]
    yy, xx = np.mgrid[sl]
    d = np.hypot(xx - x, yy - y)
    ap = d <= r
    an = (d >= rin) & (d <= rout) & (rrs > 0)
    good = rrs[ap] > 0
    flux = np.nansum(n[ap])
    var = np.nansum(np.where(rrs[ap] > 0, np.clip(n[ap], 0, None), 0) / np.where(rrs[ap] > 0, rrs[ap], 1))
    return dict(flux=flux, var=var, ann=np.nanmedian(n[an]) if an.sum() > 5 else np.nan,
                npix=ap.sum(), cover=good.mean(), rrmed=np.median(rrs[ap]))


def mag(f, band):
    return -2.5 * np.log10(f) + ZP[band] if f > 0 else np.nan


def comparison_positions(w, shape, n=400):
    """Random positions 20"-180" from nucleus, avoiding 12" around target."""
    out = []
    while len(out) < n:
        r = rng.uniform(20, 180); th = rng.uniform(0, 2 * np.pi)
        c = GAL.spherical_offsets_by(r * np.cos(th) * u.arcsec, r * np.sin(th) * u.arcsec)
        if c.separation(T).arcsec < 12: continue
        out.append(c)
    return SkyCoord(out)


res = {"target": {"ra": T.ra.deg, "dec": T.dec.deg}, "mu": MU, "A": A, "zp": ZP,
       "aperture_arcsec": 6.0, "annulus_arcsec": [9.0, 15.0], "apcor_total_mag": APCOR}

# ---------- PSF check of aperture correction ----------
psfchk = {}
for band, b in BANDS.items():
    p = fits.getdata(os.path.join(D, f"NGA_NGC3621-{b}-psf_eq.fits.gz"))[0]
    yy, xx = np.indices(p.shape); d = np.hypot(xx - 40, yy - 40)
    p = p - np.median(p[(d > 30) & (d < 40)])
    ee6 = p[d <= 4].sum() / p[d <= 11.53].sum()   # 6" relative to 17.3"
    psfchk[band] = {"EE_6_over_17p3": float(ee6), "corr_6_to_17p3_mag": float(-2.5 * np.log10(ee6)),
                    "Morrissey_6_to_17p3_mag": {"FUV": 0.15 - 0.07, "NUV": 0.12 - 0.05}[band]}
res["psf_check"] = psfchk

# ---------- coadd ----------
coadd = {}
comp = None
for band, b in BANDS.items():
    h, w, im, sky, rr = load("NGA_NGC3621", b)
    net = im - sky
    x, y = w.world_to_pixel(T)
    s = ap_stats(net, rr, x, y)
    if comp is None:
        comp = comparison_positions(w, im.shape)
    cx, cy = w.world_to_pixel(comp)
    cs = [ap_stats(net, rr, a, bb) for a, bb in zip(cx, cy)]
    cflux = np.array([c["flux"] for c in cs]); cann = np.array([c["ann"] for c in cs])
    cexc = cflux - cann * s["npix"]
    exc = s["flux"] - s["ann"] * s["npix"]
    # comparison apertures with local SB within factor 2 of the target's
    sel = (cann > 0.5 * s["ann"]) & (cann < 2 * s["ann"]) & np.isfinite(cexc)
    sig_conf = 1.4826 * np.median(np.abs(cexc[sel] - np.median(cexc[sel])))
    sig_pois = np.sqrt(s["var"])
    sb_ap = s["flux"] / (s["npix"] * PIX ** 2)
    sb_ann = s["ann"] / PIX ** 2
    lim3 = max(exc, 0) + 3 * sig_conf
    m_ap = mag(s["flux"], band)
    m_tot = m_ap - APCOR[band]
    m_lim = mag(lim3, band) - APCOR[band]
    exp = float(np.median(rr[int(y) - 3:int(y) + 4, int(x) - 3:int(x) + 4]))
    pct = float((cexc[sel] < exc).mean())
    coadd[band] = {
        "exptime_at_position_s": exp,
        "ap6_flux_cps": float(s["flux"]), "ap6_poisson_err_cps": float(sig_pois),
        "ap6_mag_AB_raw": float(m_ap), "ap6_mag_AB_pointsource_total": float(m_tot),
        "ap6_abs_mag": float(m_tot - MU - A[band]),
        "sb_in_aperture_mag_arcsec2": float(-2.5 * np.log10(sb_ap) + ZP[band]),
        "sb_annulus_9_15_mag_arcsec2": float(-2.5 * np.log10(sb_ann) + ZP[band]),
        "excess_over_annulus_cps": float(exc),
        "excess_over_annulus_mag": float(mag(exc, band) - APCOR[band]) if exc > 0 else None,
        "excess_sigma_confusion_cps": float(sig_conf),
        "excess_significance": float(exc / sig_conf),
        "excess_percentile_among_comparisons": pct,
        "n_comparisons_used": int(sel.sum()),
        "point_source_3sigma_limit_mag_AB": float(m_lim),
        "point_source_3sigma_limit_abs_mag": float(m_lim - MU - A[band]),
        "poisson_only_3sigma_limit_mag_AB": float(mag(3 * sig_pois, band) - APCOR[band]),
    }
    print(band, json.dumps(coadd[band], indent=1))
res["coadd"] = coadd

# ---------- visits ----------
visits = []
vfiles = sorted(glob.glob(os.path.join(D, "NGA_NGC3621_00??-fd-int.fits.gz"))) + \
         [os.path.join(D, "AIS_455_0001_sg75-fd-int.fits.gz")]
coadd_imgs = {band: load("NGA_NGC3621", b) for band, b in BANDS.items()}
for vf in vfiles:
    base = os.path.basename(vf).replace("-fd-int.fits.gz", "")
    row = {"visit": base}
    for band, b in BANDS.items():
        h, w, im, sky, rr = load(base, b)
        net = im - sky
        t0 = Time(h["EXPSTART"], format="unix"); t1 = Time(h["EXPEND"], format="unix")
        row.update(date_start=t0.isot[:19], date_end=t1.isot[:19], mjd=float((t0.mjd + t1.mjd) / 2),
                   decyear=float(Time((t0.mjd + t1.mjd) / 2, format="mjd").decimalyear),
                   eclipse=int(h.get("ECLIPSE", -1)))
        x, y = w.world_to_pixel(T)
        s = ap_stats(net, rr, x, y)
        row[f"{band}_exptime"] = float(h.get("EXPTIME", np.nan))
        row[f"{band}_cover"] = float(s["cover"])
        if s["cover"] < 0.9:
            row[f"{band}_flux"] = None; continue
        # same apertures on coadd
        hc, wc, imc, skyc, rrc = coadd_imgs[band]
        netc = imc - skyc
        xc, yc = wc.world_to_pixel(T)
        sc = ap_stats(netc, rrc, xc, yc)
        cx, cy = w.world_to_pixel(comp); ccx, ccy = wc.world_to_pixel(comp)
        fv = []; fc = []; ev = []
        for a, bb, a2, b2 in zip(cx, cy, ccx, ccy):
            sv = ap_stats(net, rr, a, bb); s2 = ap_stats(netc, rrc, a2, b2)
            if sv["cover"] < 0.99: fv.append(np.nan); fc.append(np.nan); ev.append(np.nan); continue
            fv.append(sv["flux"]); fc.append(s2["flux"]); ev.append(np.sqrt(sv["var"]))
        fv, fc, ev = map(np.array, (fv, fc, ev))
        # visit vs coadd relation over comparison apertures: fv = a*fc + b (robust;
        # a = calibration/throughput ratio, b = additive sky-level difference)
        ok = np.isfinite(fv) & (fc > 0.3 * sc["flux"]) & (fc < 3 * sc["flux"])
        a_, b_ = np.polyfit(fc[ok], fv[ok], 1)
        for _ in range(5):
            r_ = fv[ok] - (a_ * fc[ok] + b_)
            m_ = np.abs(r_) < 4 * 1.4826 * np.median(np.abs(r_))
            a_, b_ = np.polyfit(fc[ok][m_], fv[ok][m_], 1)
        resid = (fv - (a_ * fc + b_)) / a_                 # in coadd cps units
        near = ok & (fc > 0.5 * sc["flux"]) & (fc < 2 * sc["flux"])
        sig_emp = 1.4826 * np.median(np.abs(resid[near] - np.median(resid[near])))
        # the coadd contains this visit with weight w, so a transient confined to the
        # visit is diluted in (visit - coadd) by (1 - w): correct for it.
        wv = row[f"{band}_exptime"] / 12106.6 if base.startswith("NGA") else 0.0
        dv = (s["flux"] - (a_ * sc["flux"] + b_)) / a_ / (1 - wv)
        err_p = np.sqrt(s["var"]) / a_ / (1 - wv)
        sig_emp = sig_emp / (1 - wv)
        err = max(err_p, sig_emp)
        row[f"{band}_coadd_weight"] = float(wv)
        pct = float((resid[near] < dv).mean())
        row[f"{band}_flux"] = float(s["flux"])
        row[f"{band}_flux_err_poisson"] = float(np.sqrt(s["var"]))
        row[f"{band}_mag_ap6"] = float(mag(s["flux"], band))
        row[f"{band}_coadd_flux_same_ap"] = float(sc["flux"])
        row[f"{band}_fit_slope"] = float(a_)
        row[f"{band}_fit_offset_cps"] = float(b_)
        row[f"{band}_ncomp"] = int(near.sum())
        row[f"{band}_comp_resid_sigma_cps"] = float(sig_emp)
        row[f"{band}_poisson_sigma_cps"] = float(err_p)
        row[f"{band}_delta_cps"] = float(dv)
        row[f"{band}_delta_err_cps"] = float(err)
        row[f"{band}_delta_sigma"] = float(dv / err)
        row[f"{band}_frac_change"] = float(dv / sc["flux"])
        row[f"{band}_delta_percentile_among_comps"] = pct
        lim = max(dv, 0) + 3 * err
        row[f"{band}_excess_3sig_lim_mag"] = float(mag(lim, band) - APCOR[band])
        row[f"{band}_excess_3sig_lim_absmag"] = float(mag(lim, band) - APCOR[band] - MU - A[band])
    row["in_window_2004.4_2013.0"] = bool(WIN[0].mjd <= row["mjd"] <= WIN[1].mjd)
    visits.append(row)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()})

res["visits"] = visits
# constancy tests (NGA visits only, exclude AIS which overlaps in time with visits 7-9)
for band in BANDS:
    z = np.array([v[f"{band}_delta_sigma"] for v in visits if v.get(f"{band}_flux") is not None and v["visit"].startswith("NGA")])
    fr = np.array([v[f"{band}_frac_change"] for v in visits if v.get(f"{band}_flux") is not None and v["visit"].startswith("NGA")])
    from scipy import stats
    chi2 = float(np.sum(z ** 2)); dof = len(z)
    res.setdefault("variability", {})[band] = {
        "chi2": chi2, "n": dof, "p_value": float(stats.chi2.sf(chi2, dof)),
        "max_abs_sigma": float(np.max(np.abs(z))), "rms_frac_change": float(np.std(fr)),
        "max_frac_change": float(fr[np.argmax(np.abs(fr))])}
    e = np.array([v[f"{band}_delta_err_cps"] for v in visits if v.get(f"{band}_flux") is not None and v["visit"].startswith("NGA")])
    d = z * e; wm = np.sum(d / e**2) / np.sum(1 / e**2)
    chi2m = float(np.sum(((d - wm) / e) ** 2))
    res["variability"][band].update(weighted_mean_delta_cps=float(wm), chi2_about_mean=chi2m,
        dof_about_mean=dof - 1, p_value_about_mean=float(stats.chi2.sf(chi2m, dof - 1)),
        max_abs_sigma_about_mean=float(np.max(np.abs((d - wm) / e))))
print(json.dumps(res["variability"], indent=1))
print(json.dumps(res["psf_check"], indent=1))

import csv
keys = sorted({k for v in visits for k in v})
with open(os.path.join(HERE, "visits.csv"), "w", newline="") as fh:
    wtr = csv.DictWriter(fh, fieldnames=keys); wtr.writeheader(); [wtr.writerow(v) for v in visits]
with open(os.path.join(HERE, "results_photometry.json"), "w") as fh:
    json.dump(res, fh, indent=1)
