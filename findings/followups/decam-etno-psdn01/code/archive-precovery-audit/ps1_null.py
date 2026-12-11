"""Calibrated significance of the PS1 2009-2014 stack along the W84-only path of PSDN01.

The same p9watch difference stamps as ps1_stack.py (80" cutouts). A matched-filter stack is formed for every offset
(dx, dy) of the whole path on a 0.25" grid out to +-30" (a displaced path = a decoy path with the same warps, PSF and
sky). The map is normalised by its robust scatter in the 6"-30" annulus, so the S/N is empirical. Reported:
  * S/N at the nominal W84-only path (0, 0), and the expected S/N for the DECam H (flux ratio);
  * the highest S/N within 3" of the nominal path, and the false-alarm probability of a peak that high within a 3"
    circle, from the same statistic on decoy circles in the annulus;
  * the same per season, per band, and for 2009-2012 vs 2013-2014.

    python ps1_null.py TRACK.npz OUT_DIR
"""
import json, math, sys
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackeph as T

trk = T.Track(sys.argv[1])
dossier = T.patch_p9watch(trk.pv.shape[1])
from p9watch import precovery as P

out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
tr = T.P9Track(trk)


def phot(t, band):
    ep = dossier.ephemeris(tr, np.atleast_1d(t), n_mc=20)
    return np.array([T.O.v_mag(T.H_V, R, D, 1.0) for R, D in zip(ep["R"], ep["delta"])]) + P.BAND_OFFSET.get(band, 0.0)


P.ARCHIVES["ps1"]["span"] = (55000, 57100)
P.PS1_PIX = 1e-3     # only sets the stamp size in cutouts(): every stamp is size_max (90") so decoy paths fit
ep = P.cutouts(tr, phot, out, filters="grizy", max_epochs=400, size_max=360)
use = [e for e in ep if e["template"] and np.isfinite(e["sigma_pix"]) and e["sigma_pix"] > 0]
print(f"{len(ep)} warps, {len(use)} with template", flush=True)
STEP, RMAX = 0.25, 30.0
grid = np.arange(-RMAX, RMAX + STEP / 2, STEP)
gx, gy = np.meshgrid(grid, grid)
rr = np.hypot(gx, gy)
vref = min(e["mag_pred"] - P.BAND_OFFSET.get(e["band"], 0) for e in use)
fpred = 10 ** (-0.4 * (vref - 25))
layers = []
for e in use:
    F, V = P.flux_map(e["_diff"], e["sigma_pix"], e["seeing_pix"])
    g = 10 ** (-0.4 * (e["mag_pred"] - vref))
    cosd = math.cos(math.radians(e["dec"]))
    x, y = e["_wcs"].pix(e["ra"] + gx / 3600 / cosd, e["dec"] + gy / 3600)
    f = ndimage.map_coordinates(F, [y, x], order=1, cval=np.nan) / g
    v = ndimage.map_coordinates(np.where(np.isfinite(V), V, 1e30), [y, x], order=1, cval=1e30) / g ** 2
    ok = np.isfinite(f) & (v < 1e29) & (v > 0)
    w = np.where(ok, 1 / np.where(ok, v, 1), 0)
    layers.append((e, np.where(ok, f, 0) * w, w))


def stat(sel, label):
    num = sum(l[1] for l in sel); den = sum(l[2] for l in sel)
    S = num / np.sqrt(np.maximum(den, 1e-30))
    ann = (rr >= 6) & (rr <= RMAX) & np.isfinite(S) & (den > 0.5 * den[rr < 1].mean())
    s_rob = P._robust_sigma(S[ann])
    Sc = S / s_rob
    c = len(grid) // 2
    if den[c, c] <= 0 or not np.isfinite(s_rob):
        return dict(label=label, n_warps=len(sel), skipped="no coverage at the nominal path"), None
    inner = rr <= 3.0
    pk = np.unravel_index(np.argmax(np.where(inner, Sc, -np.inf)), Sc.shape)
    # decoy circles of radius 3" centred on a lattice in the annulus (independent, non-overlapping)
    dmax = []
    for cx in np.arange(-24, 24.1, 6.5):
        for cy in np.arange(-24, 24.1, 6.5):
            if math.hypot(cx, cy) < 9 or math.hypot(cx, cy) > RMAX - 3.5:
                continue
            m = np.hypot(gx - cx, gy - cy) <= 3.0
            vals = Sc[m & ann]
            if vals.size > 0.5 * inner.sum():
                dmax.append(float(np.nanmax(vals)))
    dmax = np.array(dmax)
    r = dict(label=label, n_warps=len(sel), robust_sigma_raw=float(s_rob), snr_nominal=float(Sc[c, c]),
             flux_ratio_nominal=float(num[c, c] / den[c, c] / fpred),
             flux_ratio_err=float(1 / math.sqrt(den[c, c]) / fpred * s_rob),
             expected_snr=float(fpred * math.sqrt(den[c, c]) / s_rob),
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
    m = l[0]["mjd"]
    yr = int((m - 51544.5) / 365.25 + 2000.0 + 0.5)    # season labelled by the January it contains
    seasons.setdefault(yr, []).append(l)
for yr in sorted(seasons):
    res.append(stat(seasons[yr], f"season {yr - 1}-{yr % 100:02d}")[0])
for b in "grizy":
    sel = [l for l in layers if l[0]["band"] == b]
    if len(sel) >= 3:
        res.append(stat(sel, f"band {b}")[0])
res.append(stat([l for l in layers if l[0]["mjd"] < 56110], "2009-2012 (half 1)")[0])
res.append(stat([l for l in layers if l[0]["mjd"] >= 56110], "2012-2014 (half 2)")[0])
warps = [dict(file=l[0]["file"], mjd=l[0]["mjd"], date=l[0]["date"], band=l[0]["band"], mag_pred=l[0]["mag_pred"],
              sigma_major=l[0]["sigma_major"], seeing_pix=l[0]["seeing_pix"]) for l in layers]
(out / "ps1_null.json").write_text(json.dumps(dict(vref=vref, results=res, warps=warps), indent=1))
for r in res:
    if "skipped" in r:
        print(r); continue
    print(f"{r['label']:22s} n={r['n_warps']:3d} S/N(nominal)={r['snr_nominal']:+.2f} (expected {r['expected_snr']:.2f}, "
          f"flux ratio {r['flux_ratio_nominal']:+.2f}+-{r['flux_ratio_err']:.2f})  peak<3\" {r['peak3']['snr']:.2f} at "
          f"({r['peak3']['dx']:+.2f},{r['peak3']['dy']:+.2f}) FAP {r['fap_peak3']}  [{r['n_decoy_circles']} decoys] rawsig {r['robust_sigma_raw']:.2f} ptfrac {r['frac_decoy_points_ge_nominal']:.3f}")
