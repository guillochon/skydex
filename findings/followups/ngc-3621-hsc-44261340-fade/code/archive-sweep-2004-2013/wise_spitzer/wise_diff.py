"""Step A2: WISE W1/W2 difference test at HSC 44261340.
- Inputs: L1b single-exposure cutouts (600") of every frame containing the star (dl_wise.py):
  2010-06 cryogenic 4-band, 2010-12 post-cryo 2-band, NEOWISE-R 2013-12 .. 2024-06.
- Each frame: DN -> uJy/pix with MAGZP (F0 = 309.54 / 171.79 Jy), background = clipped median of pixels > 4.5' from
  the nucleus, reprojected (bilinear, flux-conserving pixel-area scaling) onto a common 1.375"/pix TAN grid.
- Visit stacks = 3-sigma-clipped mean of the frames of each ~6-month visit. Reference = clipped mean of ALL NEOWISE frames.
- Forced photometry: Gaussian-PSF-weighted flux (FWHM 6.1"/6.8") after subtracting an 15-25" annulus median,
  scaled to AllWISE w?mpro using isolated catalogue stars measured on the reference stack.
- Empirical noise: same measurement at random disk positions (<3.5' from the nucleus, >15" from the star, local
  reference surface brightness within x0.5-2 of the star's) on every difference image; sigma = 1.4826 MAD."""
import glob, json, re, numpy as np, psutil, pyvo, warnings
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats, sigma_clip
from astropy.table import Table
import astropy.units as u
from reproject import reproject_interp
warnings.simplefilter("ignore", FITSFixedWarning); warnings.simplefilter("ignore", RuntimeWarning)
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
RA, DEC = 169.553735, -32.828286; S = SkyCoord(RA, DEC, unit="deg"); NUC = SkyCoord(169.56875, -32.8141667, unit="deg")
F0 = {1: 309.54, 2: 171.79}; FWHM = {1: 6.1, 2: 6.8}; PIX = 1.375; N = 301
hdr = fits.Header(dict(NAXIS=2, NAXIS1=N, NAXIS2=N, CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=RA, CRVAL2=DEC,
                       CRPIX1=(N + 1) / 2, CRPIX2=(N + 1) / 2, CDELT1=-PIX / 3600, CDELT2=PIX / 3600))
WO = WCS(hdr)
yy, xx = np.mgrid[:N, :N]
def load(f, band):
    with fits.open(f) as h:
        d = h[0].data.astype(float); H = h[0].header
    w = WCS(H)
    sx_, sy_ = w.world_to_pixel_values(RA, DEC)
    if min(sx_, sy_, d.shape[1] - 1 - sx_, d.shape[0] - 1 - sy_) < 30: return None, None  # star >=82" from cutout edge
    jy = F0[band] * 10 ** (-0.4 * H["MAGZP"]) * 1e6  # uJy per DN
    d = d * jy
    py, px = np.mgrid[:d.shape[0], :d.shape[1]]
    ra, de = w.pixel_to_world_values(px, py)
    far = SkyCoord(ra, de, unit="deg").separation(NUC).arcmin > 4.5
    bg = sigma_clipped_stats(d[far & np.isfinite(d)], sigma=3)[1]
    d = d - bg
    area_in = w.proj_plane_pixel_area().to(u.arcsec ** 2).value
    r, fp = reproject_interp((d, w), WO, shape_out=(N, N))
    r = r * (PIX ** 2 / area_in); r[fp < 0.5] = np.nan
    return r, H["MJD_OBS"] if "MJD_OBS" in H else Time(H["DATE_OBS"]).mjd
def psf(x0, y0, band):
    s = FWHM[band] / PIX / 2.3548
    p = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * s ** 2)); return p / p.sum()
def forced(img, pos, band):
    x, y = WO.world_to_pixel(pos)
    x = np.atleast_1d(x); y = np.atleast_1d(y); out = []
    for x0, y0 in zip(x, y):
        rr = np.hypot(xx - x0, yy - y0) * PIX
        ann = img[(rr > 15) & (rr < 25)]; ann = ann[np.isfinite(ann)]
        if len(ann) < 50: out.append(np.nan); continue
        P = psf(x0, y0, band); m = (rr < 1.5 * FWHM[band]) & np.isfinite(img)
        out.append(np.sum(P[m] * (img[m] - np.median(ann))) / np.sum(P[m] ** 2))
    return np.array(out)
res = {"method": __doc__}
# AllWISE calibration stars in the stamp
tap = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
cat = tap.run_sync(f"SELECT ra, dec, w1mpro, w2mpro, w1sigmpro, w2sigmpro, ext_flg, nb, cc_flags FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},0.08))=1").to_table()
rng = np.random.default_rng(2)
stamps = {}
for band in (1, 2):
    files = sorted(glob.glob(f"data/l1b/*-w{band}-int-1b.fits"))
    ims, mjd, kind = [], [], []
    for f in files:
        r, t = load(f, band)
        if r is None: continue
        ims.append(r); mjd.append(t); kind.append("neowise" if "neowiser" in f else "wise2010")
    ims = np.array(ims); mjd = np.array(mjd); kind = np.array(kind)
    o = np.argsort(mjd); ims, mjd, kind = ims[o], mjd[o], kind[o]
    grp = np.concatenate([[0], np.cumsum(np.diff(mjd) > 30)])
    stack = lambda sel: sigma_clip(ims[sel], sigma=3, axis=0, maxiters=3).mean(axis=0).filled(np.nan)
    ref = stack(kind == "neowise")
    # calibration on the reference stack
    allp = SkyCoord(cat["ra"], cat["dec"], unit="deg"); nn = np.array([np.sort(p.separation(allp).arcsec)[1] for p in allp])
    c = cat[np.isin(cat["ext_flg"], [0, 2]) & (cat["nb"] == 1) & (np.array([str(x) for x in cat["cc_flags"]]) == "0000") & (nn > 15)]  # PSF-like (ext_flg 2 = only XSC-area flag), isolated
    mcol = f"w{band}mpro"; c = c[(c[mcol] > 10.5) & (c[mcol] < 15.0)]
    cpos = SkyCoord(c["ra"], c["dec"], unit="deg")
    cx, cy = WO.world_to_pixel(cpos); ok = (cx > 20) & (cy > 20) & (cx < N - 20) & (cy < N - 20) & (cpos.separation(NUC).arcmin > 1.5)
    meas = forced(ref, cpos[ok], band); catf = F0[band] * 10 ** (-0.4 * np.asarray(c[mcol][ok])) * 1e6
    g = np.isfinite(meas) & (meas > 0)
    scale = float(np.median(catf[g] / meas[g])) if g.sum() >= 3 else 1.0
    # random disk positions
    n = 4000; rr = 210 * np.sqrt(rng.random(n)); th = 2 * np.pi * rng.random(n)
    rpos = NUC.spherical_offsets_by(rr * np.cos(th) * u.arcsec, rr * np.sin(th) * u.arcsec)
    rpos = rpos[rpos.separation(S).arcsec > 15]
    rx, ry = WO.world_to_pixel(rpos); okr = (rx > 25) & (ry > 25) & (rx < N - 25) & (ry < N - 25); rpos = rpos[okr]
    sx, sy = WO.world_to_pixel(S)
    sb = lambda img, pos: np.array([np.nanmedian(img[int(round(y)) - 3:int(round(y)) + 4, int(round(x)) - 3:int(round(x)) + 4]) for x, y in zip(*WO.world_to_pixel(pos))])
    sb_star = float(sb(ref, S[None])[0]); sb_r = sb(ref, rpos); msel = (sb_r > 0.5 * sb_star) & (sb_r < 2 * sb_star); rpos_m = rpos[msel]
    def diffstat(img, label):
        d = img - ref
        fs = float(forced(d, S[None], band)[0]) * scale
        fr = forced(d, rpos_m, band) * scale; fr = fr[np.isfinite(fr)]
        med = float(np.median(fr)); sig = float(1.4826 * np.median(abs(fr - med)))
        return dict(label=label, flux_uJy=round(fs, 2), random_median_uJy=round(med, 2), sigma_emp_uJy=round(sig, 2),
                    n_random=int(len(fr)), snr=round((fs - med) / sig, 2), star_percentile=round(float((fr < fs).mean() * 100), 1)), d
    visits = []
    for gi in np.unique(grp):
        sel = grp == gi
        st = stack(sel) if sel.sum() > 2 else ims[sel].mean(axis=0)
        dct, d = diffstat(st, f"visit {gi}")
        dct.update(mjd=round(float(mjd[sel].mean()), 2), year=round(float(Time(mjd[sel].mean(), format="mjd").decimalyear), 3),
                   n_frames=int(sel.sum()), kind=str(kind[sel][0]))
        visits.append(dct)
        if gi == 0: stamps[f"W{band}_2010a_minus_ref"] = d
        if gi == 1: stamps[f"W{band}_2010b_minus_ref"] = d
    w10 = stack(kind == "wise2010")
    d10, dimg = diffstat(w10, "2010 (Jun+Dec) stack minus NEOWISE 2013.99-2023.43 ref (2023.99 and 2024.42 visits unavailable: IBE HTTP 500)")
    d10.update(n_frames=int((kind == "wise2010").sum()), year=round(float(Time(mjd[kind == "wise2010"].mean(), format="mjd").decimalyear), 3))
    stamps[f"W{band}_2010_minus_ref"] = dimg; stamps[f"W{band}_ref"] = ref; stamps[f"W{band}_2010"] = w10
    # reference stack noise: forced flux on ref at star vs random (crowding / confusion level)
    fsr = float(forced(ref, S[None], band)[0]) * scale; frr = forced(ref, rpos_m, band) * scale; frr = frr[np.isfinite(frr)]
    res[f"W{band}"] = dict(n_frames_total=int(len(ims)), n_frames_2010=int((kind == "wise2010").sum()), n_frames_neowise=int((kind == "neowise").sum()),
                           calib_scale_gauss_to_allwise=round(scale, 3), n_calib_stars=int(g.sum()), calib_ratio_scatter=round(float(1.4826 * np.median(abs(catf[g] / meas[g] - scale))), 3) if g.sum() >= 3 else None,
                           ref_surface_brightness_star_uJy_per_pix=round(sb_star, 3), n_random_matched=int(msel.sum()),
                           diff_2010=d10, visits=visits,
                           ref_stack_forced_flux_at_star_uJy=round(fsr, 1),
                           ref_stack_random_median_uJy=round(float(np.median(frr)), 1), ref_stack_random_sigma_uJy=round(float(1.4826 * np.median(abs(frr - np.median(frr)))), 1),
                           neowise_visit_diff_scatter_at_star_uJy=round(float(np.std([v["flux_uJy"] for v in visits if v["kind"] == "neowise"])), 2))
    print(band, json.dumps({k: v for k, v in res[f"W{band}"].items() if k != "visits"}, indent=1))
    for v in visits: print("  ", v)
# prediction from Spitzer fading (linear 2004.43 -> 0 at 2014.2, the start of SPIRITS)
t0, t1 = 2004.43, 2014.2
pred = {}
for band, f0 in ((1, 9.45), (2, 7.82)):
    for lab in ("diff_2010",):
        y = res[f"W{band}"][lab]["year"]
        pred[f"W{band}"] = dict(year=y, linear_fade_uJy=round(f0 * (t1 - y) / (t1 - t0), 2), no_fade_until_after_2010_uJy=f0,
                                sigma_emp_uJy=res[f"W{band}"][lab]["sigma_emp_uJy"],
                                linear_fade_in_sigma=round(f0 * (t1 - y) / (t1 - t0) / res[f"W{band}"][lab]["sigma_emp_uJy"], 3),
                                max_in_sigma=round(f0 / res[f"W{band}"][lab]["sigma_emp_uJy"], 3))
res["prediction"] = pred
print(json.dumps(pred, indent=1))
json.dump(res, open("wise_diff_results.json", "w"), indent=1, default=float)
np.savez_compressed("data/wise_stamps.npz", **{k: v.astype(np.float32) for k, v in stamps.items()})
