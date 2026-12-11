"""Calibrated significance of the Pan-STARRS1 2009-2014 warps stacked along the W84-only path of PSDN01.

1. Warps on the path. The geocentric path (MJD 55000-57100) is sampled every 0.1 deg; the PS1 image server lists the
   warps covering each sample point, which gives the nights PS1 observed near the path. For each such night the
   warps covering the prediction at that night (F51, topocentric) are listed again and kept.
2. Difference images. For each warp: a 360 x 360 pixel (90") cutout centred on the prediction and the same cutout of
   the 3pi stack of that skycell and band. Both are scaled to zero point 25 (warp: FPA.ZP + 2.5 log10 EXPTIME; stack:
   25 + 2.5 log10 EXPTIME). Difference = warp - stack - median; stack sources (smoothed stack > 3 sigma, grown by the
   seeing) and blank pixels are masked. sigma_pix = robust scatter of the unmasked difference.
3. Matched filter. Gaussian PSF with the warp's CHIP.SEEING FWHM. With mask weights w, the PSF flux map is
   F = (w D) * P / (w * P^2) and its variance sigma_pix^2 / (w * P^2) (* = correlation).
4. Stack. The predicted flux of each warp comes from the skydex DECam absolute magnitudes (H_g 7.58, H_r 7.15,
   H_i 6.90, H_z 6.42, y taken equal to z; HG with G = 0.15) and the geometry. For every offset (dx, dy) of the whole
   path on a 0.25" grid out to +-30" (a displaced path = a decoy path with the same warps, PSF and sky) the inverse-
   variance mean of F / F_pred is formed. The map of its S/N is normalised by its robust scatter in the 6"-30" annulus,
   so the S/N is empirical. Reported:
   * S/N at the nominal W84-only path (0, 0), and the S/N expected if the flux ratio is 1;
   * the highest S/N within 3" of the nominal path, and the false-alarm probability of a peak that high within a 3"
     circle, from the same statistic on decoy circles in the annulus;
   * the same per season, per band, and for 2009-2012 vs 2012-2014.

    python ps1_null.py TRACK.npz OUT_DIR
"""
import json, math, sys
from pathlib import Path

import numpy as np
from astropy.time import Time
from astropy.wcs import WCS
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive as A
import trackeph as T

trk = T.Track(sys.argv[1])
out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
cache = out / "cache"; cache.mkdir(exist_ok=True)
MJD_LO, MJD_HI, SIZE, PIX = 55000.0, 57100.0, 360, 0.25
H = dict(g=7.58, r=7.15, i=6.90, z=6.42, y=6.42)


def pred(mjd, stn="F51"):
    _, _, _, ra, dec, _ = trk.radec(list(Time(np.atleast_1d(mjd), format="mjd", scale="utc").isot), stn)
    return ra[:, 0], dec[:, 0]


def sep_deg(ra1, de1, ra2, de2):
    return np.hypot(((ra1 - ra2 + 180) % 360 - 180) * np.cos(np.radians(de2)), de1 - de2)


# ---------------------------------------------------------------- 1. warps on the path
lst = out / "warp_list.json"
if lst.exists():
    warps = json.loads(lst.read_text())
else:
    t = np.arange(MJD_LO, MJD_HI, 1.0)
    ra, de = pred(t, "500")
    pts = [0]
    for k in range(1, len(t)):
        if sep_deg(ra[k], de[k], ra[pts[-1]], de[pts[-1]]) >= 0.1:
            pts.append(k)
    nights = set()
    for n, k in enumerate(pts):
        ms = np.array([float(w["mjd"]) for w in A.ps1_list(ra[k], de[k], "warp", "grizy")])
        ms = ms[(ms >= MJD_LO) & (ms <= MJD_HI)]
        if ms.size:
            r2, d2 = pred(ms, "500")
            for m in ms[sep_deg(r2, d2, ra[k], de[k]) < 0.6]:
                nights.add(int(round(m - 0.3)))          # night label: Hawaii nights run 0.2-0.8 in MJD fraction
        if n % 25 == 0:
            print(f"listing {n}/{len(pts)}: {len(nights)} nights", flush=True)
    warps = {}
    for night in sorted(nights):
        r0, d0 = pred(night + 0.55)
        for w in A.ps1_list(r0[0], d0[0], "warp", "grizy"):
            m = float(w["mjd"])
            if abs(m - (night + 0.55)) < 0.5:
                warps[w["shortname"]] = dict(file=w["shortname"], path=w["filename"], mjd=m, band=w["filter"],
                                             projcell=w["projcell"], subcell=w["subcell"], badflag=w["badflag"])
    warps = sorted(warps.values(), key=lambda w: w["mjd"])
    lst.write_text(json.dumps(warps, indent=1))
print(f"{len(warps)} warps listed on the path", flush=True)

# ---------------------------------------------------------------- 2-3. difference images and flux maps
def gauss_psf(sig):
    h = int(math.ceil(4 * sig))
    y, x = np.mgrid[-h:h + 1, -h:h + 1]
    p = np.exp(-(x * x + y * y) / (2 * sig * sig))
    return p / p.sum()


epochs = []
for w in warps:
    ra0, de0 = (float(v[0]) for v in pred(w["mjd"]))
    try:
        hw, iw = A.ps1_cutout(w["path"], ra0, de0, SIZE, cache)
    except Exception as ex:
        print(w["file"], "warp cutout failed", str(ex)[:80], flush=True)
        continue
    sk = f"/rings.v3.skycell/{int(w['projcell']):04d}/{int(w['subcell']):03d}/rings.v3.skycell.{int(w['projcell']):04d}." \
         f"{int(w['subcell']):03d}.stk.{w['band']}.unconv.fits"
    try:
        hs, ist = A.ps1_cutout(sk, ra0, de0, SIZE, cache)
    except Exception:
        hs = ist = None
    mid = float(hw["MJD-OBS"]) + float(hw["EXPTIME"]) / 2 / 86400
    ra_, de_ = (float(v[0]) for v in pred(mid))
    ell = trk.ellipse([Time(mid, format="mjd").isot], "F51")[0]
    mag = T.O.v_mag(H[w["band"]], ell["r"], ell["delta"], ell["alpha"])
    rec = dict(w, mjd_mid=mid, date=Time(mid, format="mjd").isot[:10], ra=ra_, dec=de_, mag_pred=mag,
               sigma_major=ell["a"], seeing_fwhm_pix=float(hw.get("CHIP.SEEING", np.nan)), template=ist is not None)
    wcs = WCS(hw)
    x, y = (float(v) for v in wcs.all_world2pix(ra_, de_, 0))
    cen = iw[int(y) - 20:int(y) + 21, int(x) - 20:int(x) + 21] if 20 <= x < SIZE - 20 and 20 <= y < SIZE - 20 else np.array([])
    if cen.size == 0 or np.mean(np.isfinite(cen) & (cen != 0)) < 0.5:
        print(w["file"], "prediction not covered", flush=True)
        continue
    if ist is None or np.mean(np.isfinite(ist[int(y) - 20:int(y) + 21, int(x) - 20:int(x) + 21])) < 0.5:
        rec["template"] = False
        epochs.append(rec)
        print(w["file"], "no stack", flush=True)
        continue
    sw = 10 ** (-0.4 * (float(hw["FPA.ZP"]) + 2.5 * math.log10(float(hw["EXPTIME"])) - 25))
    ss = 10 ** (-0.4 * (2.5 * math.log10(float(hs["EXPTIME"]))))
    W, S = iw * sw, ist * ss
    bad = ~np.isfinite(W) | ~np.isfinite(S) | (iw == 0)
    D = np.where(bad, 0.0, W - S)
    sig_pix = rec["seeing_fwhm_pix"] / 2.3548 if np.isfinite(rec["seeing_fwhm_pix"]) and rec["seeing_fwhm_pix"] > 0 else 1.0 / PIX / 2.3548
    Ssm = ndimage.gaussian_filter(np.where(bad, 0.0, S - np.median(S[~bad])), sig_pix)
    s_sm = A.robust_sigma(Ssm[~bad])
    src = ndimage.binary_dilation(Ssm > 3 * s_sm, iterations=int(math.ceil(1.5 * sig_pix)))
    mask = bad | src
    D = np.where(mask, 0.0, D - np.median(D[~mask]))
    sp = A.robust_sigma(D[~mask])
    P = gauss_psf(sig_pix)
    wts = (~mask).astype(float)
    num = ndimage.correlate(D * wts, P, mode="constant")
    den = ndimage.correlate(wts, P * P, mode="constant")
    F = np.where(den > 0.3 * (P * P).sum(), num / np.maximum(den, 1e-30), np.nan)
    V = np.where(np.isfinite(F), sp * sp / np.maximum(den, 1e-30), np.nan)
    rec.update(sigma_pix=float(sp), masked_frac=float(mask.mean()), _F=F, _V=V, _wcs=wcs)
    epochs.append(rec)
use = [e for e in epochs if e["template"] and np.isfinite(e.get("sigma_pix", np.nan)) and e["sigma_pix"] > 0]
print(f"{len(epochs)} warps with the prediction on the image, {len(use)} with a stack", flush=True)

# ---------------------------------------------------------------- 4. stack along the path and its decoys
STEP, RMAX = 0.25, 30.0
grid = np.arange(-RMAX, RMAX + STEP / 2, STEP)
gx, gy = np.meshgrid(grid, grid)
rr = np.hypot(gx, gy)
layers = []
for e in use:
    fpred = 10 ** (-0.4 * (e["mag_pred"] - 25))
    cosd = math.cos(math.radians(e["dec"]))
    x, y = e["_wcs"].all_world2pix(e["ra"] + gx / 3600 / cosd, e["dec"] + gy / 3600, 0)
    f = ndimage.map_coordinates(e["_F"], [y, x], order=1, cval=np.nan) / fpred
    v = ndimage.map_coordinates(np.where(np.isfinite(e["_V"]), e["_V"], 1e30), [y, x], order=1, cval=1e30) / fpred ** 2
    ok = np.isfinite(f) & (v < 1e29) & (v > 0)
    wt = np.where(ok, 1 / np.where(ok, v, 1), 0)
    layers.append((e, np.where(ok, f, 0) * wt, wt))


def stat(sel, label):
    num = sum(l[1] for l in sel); den = sum(l[2] for l in sel)
    S = num / np.sqrt(np.maximum(den, 1e-30))
    c = len(grid) // 2
    ann = (rr >= 6) & (rr <= RMAX) & np.isfinite(S) & (den > 0.5 * den[rr < 1].mean())
    s_rob = A.robust_sigma(S[ann])
    if den[c, c] <= 0 or not np.isfinite(s_rob):
        return dict(label=label, n_warps=len(sel), skipped="no coverage at the nominal path"), None
    Sc = S / s_rob
    inner = rr <= 3.0
    pk = np.unravel_index(np.argmax(np.where(inner, Sc, -np.inf)), Sc.shape)
    # decoy circles of radius 3" centred on a lattice in the annulus (independent, non-overlapping)
    dmax = []
    for cx in np.arange(-24, 24.1, 6.5):
        for cy in np.arange(-24, 24.1, 6.5):
            if math.hypot(cx, cy) < 9 or math.hypot(cx, cy) > RMAX - 3.5:
                continue
            vals = Sc[(np.hypot(gx - cx, gy - cy) <= 3.0) & ann]
            if vals.size > 0.5 * inner.sum():
                dmax.append(float(np.nanmax(vals)))
    dmax = np.array(dmax)
    r = dict(label=label, n_warps=len(sel), robust_sigma_raw=float(s_rob), snr_nominal=float(Sc[c, c]),
             flux_ratio_nominal=float(num[c, c] / den[c, c]), flux_ratio_err=float(s_rob / math.sqrt(den[c, c])),
             expected_snr=float(math.sqrt(den[c, c]) / s_rob),
             peak3=dict(dx=float(grid[pk[1]]), dy=float(grid[pk[0]]), snr=float(Sc[pk])),
             n_decoy_circles=int(dmax.size), fap_peak3=float(np.mean(dmax >= Sc[pk])) if dmax.size else None,
             decoy_circle_max_median=float(np.median(dmax)) if dmax.size else None,
             frac_decoy_points_ge_nominal=float(np.mean(Sc[ann] >= Sc[c, c])))
    return r, Sc


res = []
r, Sall = stat(layers, "all 2009-2014")
res.append(r)
np.savez_compressed(out / "ps1_null_map.npz", grid=grid, S=Sall)
seasons = {}
for l in layers:
    yr = int((l[0]["mjd"] - 51544.5) / 365.25 + 2000.0 + 0.5)    # season labelled by the January it contains
    seasons.setdefault(yr, []).append(l)
for yr in sorted(seasons):
    res.append(stat(seasons[yr], f"season {yr - 1}-{yr % 100:02d}")[0])
for b in "grizy":
    sel = [l for l in layers if l[0]["band"] == b]
    if len(sel) >= 3:
        res.append(stat(sel, f"band {b}")[0])
res.append(stat([l for l in layers if l[0]["mjd"] < 56110], "2009-2012 (half 1)")[0])
res.append(stat([l for l in layers if l[0]["mjd"] >= 56110], "2012-2014 (half 2)")[0])
keys = ("file", "mjd_mid", "date", "band", "mag_pred", "sigma_major", "seeing_fwhm_pix", "sigma_pix", "masked_frac")
table = [{k: e.get(k) for k in keys} for e in use]
other = [dict(file=e["file"], date=e["date"], band=e["band"], template=e["template"]) for e in epochs if e not in use]
(out / "ps1_null.json").write_text(json.dumps(dict(n_listed=len(warps), n_on_image=len(epochs), results=res,
                                                   warps=table, warps_without_stack=other), indent=1, default=float))
for r in res:
    if "skipped" in r:
        print(r); continue
    print(f"{r['label']:22s} n={r['n_warps']:3d} S/N(nominal)={r['snr_nominal']:+.2f} (expected {r['expected_snr']:.2f}, "
          f"flux ratio {r['flux_ratio_nominal']:+.2f}+-{r['flux_ratio_err']:.2f})  peak<3\" {r['peak3']['snr']:.2f} at "
          f"({r['peak3']['dx']:+.2f},{r['peak3']['dy']:+.2f}) FAP {r['fap_peak3']}  [{r['n_decoy_circles']} decoys] "
          f"rawsig {r['robust_sigma_raw']:.2f} ptfrac {r['frac_decoy_points_ge_nominal']:.3f}")
