"""Swift/UVOT forced photometry and difference test at HSC 44261340 (NGC 3621).

For each filter (uvw2, uvm2, uvw1, u):
 1. every snapshot (sky-image extension) -> rate = counts / exposure, reprojected to a
    common TAN grid centred on the star (1.0"/pix, 401x401 = 6.7').
 2. template = exposure-weighted mean of aspect-corrected snapshots; each snapshot is
    registered to it by phase cross-correlation (shift kept if < 4").
 3. snapshots are combined per obsid (epoch).
 4. reference R = stack of the clean post-disappearance epochs (2017-01 .. 2024-04-10,
    i.e. before SN 2024ggi).
 5. each epoch (and the 2011-2012 stack, and the 2024+ SN-era stack): fit E = a*R + b
    over comparison apertures in the disk (r = 3"), residual at the star; noise from the
    MAD of comparison residuals with similar reference flux (and Poisson, whichever is
    larger).
Zero points: Breeveld et al. 2011 (CALDB swusens/zero points), AB: uvw2 19.11,
uvm2 18.54, uvw1 18.95, u 19.36 (Vega: 17.38, 16.85, 17.44, 18.34).
Aperture correction r=3" -> 5" (calibrated aperture) and 5" -> total are small; we adopt
3"->total = 0.15 mag (Poole et al. 2008 curve of growth, +-0.05).
Coincidence loss: the association gives ~0.1-0.5 c/s in 3", so coi loss < 1% (ignored).
"""
import glob, os, json, re
import numpy as np
import psutil
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from scipy import ndimage, stats
from skimage.registration import phase_cross_correlation
import warnings
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
T = SkyCoord(169.553735, -32.828286, unit="deg")
GAL = SkyCoord(169.5688, -32.8140, unit="deg")
SN = SkyCoord(169.59203, -32.83758, unit="deg")   # SN 2024ggi
MU = 29.11; EBV = 0.071
ZP_AB = {"uw2": 19.11, "um2": 18.54, "uw1": 18.95, "uuu": 19.36}
ZP_VEGA = {"uw2": 17.38, "um2": 16.85, "uw1": 17.44, "uuu": 18.34}
LEFF = {"uw2": 2030., "um2": 2231., "uw1": 2634., "uuu": 3465.}
NAME = {"uw2": "UVW2", "um2": "UVM2", "uw1": "UVW1", "uuu": "U"}
APCOR = 0.15
R_AP = 3.0
SN_T0 = 60411.0      # SN 2024ggi discovery MJD
N = 401; PIX = 1.0 / 3600


def ccm(lam_A, Rv=3.1):
    x = 1e4 / lam_A
    if x >= 8 or x < 1.1: raise ValueError
    if x >= 3.3:
        Fa = -0.04473 * (x - 5.9) ** 2 - 0.009779 * (x - 5.9) ** 3 if x >= 5.9 else 0
        Fb = 0.2130 * (x - 5.9) ** 2 + 0.1207 * (x - 5.9) ** 3 if x >= 5.9 else 0
        a = 1.752 - 0.316 * x - 0.104 / ((x - 4.67) ** 2 + 0.341) + Fa
        b = -3.090 + 1.825 * x + 1.206 / ((x - 4.62) ** 2 + 0.263) + Fb
    else:
        y = x - 1.82
        a = 1 + 0.17699*y - 0.50447*y**2 - 0.02427*y**3 + 0.72085*y**4 + 0.01979*y**5 - 0.77530*y**6 + 0.32999*y**7
        b = 1.41338*y + 2.28305*y**2 + 1.07233*y**3 - 5.38434*y**4 - 0.62251*y**5 + 5.30260*y**6 - 2.09002*y**7
    return (a + b / Rv) * Rv * EBV


A = {f: ccm(LEFF[f]) for f in LEFF}

G = WCS(naxis=2)
G.wcs.ctype = ["RA---TAN", "DEC--TAN"]; G.wcs.crval = [T.ra.deg, T.dec.deg]
G.wcs.crpix = [(N + 1) / 2, (N + 1) / 2]; G.wcs.cdelt = [-PIX, PIX]
yy, xx = np.indices((N, N))
xt, yt = [float(v) for v in G.world_to_pixel(T)]

rng = np.random.default_rng(7)
comp = []
while len(comp) < 500:
    r = rng.uniform(15, 190); th = rng.uniform(0, 2 * np.pi)
    c = GAL.spherical_offsets_by(r * np.cos(th) * u.arcsec, r * np.sin(th) * u.arcsec)
    if c.separation(T).arcsec < 10 or c.separation(SN).arcsec < 45: continue
    px, py = G.world_to_pixel(c)
    if 12 < px < N - 13 and 12 < py < N - 13: comp.append((float(px), float(py)))
comp = np.array(comp)


def apsum(img, var, x, y, r=R_AP):
    xi, yi = int(round(x)), int(round(y))
    sl = (slice(yi - 6, yi + 7), slice(xi - 6, xi + 7))
    d = np.hypot(xx[sl] - x, yy[sl] - y) <= r
    v = img[sl][d]
    if not np.all(np.isfinite(v)): return np.nan, np.nan
    return float(v.sum()), float(var[sl][d].sum())


def snapshots(f):
    out = []
    for sk in sorted(glob.glob(os.path.join(D, f"sw*{f}_sk.img.gz"))):
        obs = re.search(r"sw(\d{11})", sk).group(1)
        exf = sk.replace("_sk.", "_ex.")
        if not os.path.exists(exf): continue
        hs, he = fits.open(sk), fits.open(exf)
        exmap = {h.name: h for h in he[1:]}
        for h in hs[1:]:
            if h.name not in exmap or h.data is None: continue
            hd = h.header
            w = WCS(hd)
            px, py = w.world_to_pixel(T)
            if not (30 < px < hd["NAXIS1"] - 30 and 30 < py < hd["NAXIS2"] - 30): continue
            e = exmap[h.name]
            ex_r, _ = reproject_interp((e.data.astype(float), WCS(e.header)), G, shape_out=(N, N))
            ct_r, _ = reproject_interp((h.data.astype(float), w), G, shape_out=(N, N))
            # counts per 1" grid pixel; native pixel ~1.004" so ~flux conserving to <1%
            expo = float(hd.get("EXPOSURE", np.nanmax(ex_r)))
            good = ex_r > 0.6 * expo
            if good[int(yt) - 10:int(yt) + 11, int(xt) - 10:int(xt) + 11].mean() < 0.99: continue
            rate = np.where(good, ct_r / np.where(good, ex_r, 1), np.nan)
            t0 = Time(hd["DATE-OBS"]).mjd; t1 = Time(hd["DATE-END"]).mjd
            out.append(dict(obsid=obs, ext=h.name, mjd=(t0 + t1) / 2, exp=expo, rate=rate,
                            aspcorr=str(hd.get("ASPCORR", "")).strip(), date=hd["DATE-OBS"]))
        hs.close(); he.close()
    return out


def smooth(img):
    a = np.nan_to_num(img - np.nanmedian(img))
    return ndimage.gaussian_filter(a, 1.5)


results = {"zp_AB": ZP_AB, "zp_vega": ZP_VEGA, "A_lambda": A, "aperture_arcsec": R_AP,
           "apcor_3_to_total_mag": APCOR, "filters": {}}
for f in ["uw2", "um2", "uw1", "uuu"]:
    S = snapshots(f)
    if not S: continue
    print(NAME[f], len(S), "snapshots", flush=True)
    # template from aspect-corrected snapshots
    num = np.zeros((N, N)); den = np.zeros((N, N))
    for s in S:
        if s["aspcorr"] != "DIRECT": continue
        m = np.isfinite(s["rate"]); num[m] += s["rate"][m] * s["exp"]; den[m] += s["exp"]
    tmpl = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)
    c0 = slice(N // 2 - 120, N // 2 + 120)
    ts = smooth(tmpl)[c0, c0]
    for s in S:
        try:
            sh, err, _ = phase_cross_correlation(ts, smooth(s["rate"])[c0, c0], upsample_factor=10)
        except Exception:
            sh = np.array([np.nan, np.nan])
        s["shift"] = [float(sh[0]), float(sh[1])]
        if np.all(np.isfinite(sh)) and np.hypot(*sh) < 4:
            m = np.isfinite(s["rate"])
            s["rate"] = ndimage.shift(np.nan_to_num(s["rate"]), sh, order=1)
            s["rate"][~ndimage.shift(m.astype(float), sh, order=0).astype(bool)] = np.nan
            s["ok"] = True
        else:
            s["ok"] = (s["aspcorr"] == "DIRECT")
    # epochs
    ep = {}
    for s in S:
        if not s["ok"]: continue
        e = ep.setdefault(s["obsid"], dict(num=np.zeros((N, N)), den=np.zeros((N, N)), t=[], exp=0.0, n=0))
        m = np.isfinite(s["rate"])
        e["num"][m] += s["rate"][m] * s["exp"]; e["den"][m] += s["exp"]; e["t"].append(s["mjd"]); e["exp"] += s["exp"]; e["n"] += 1
    for k, e in ep.items():
        full = e["den"] > 0.8 * e["den"].max()
        e["img"] = np.where(full, e["num"] / np.where(full, e["den"], 1), np.nan)
        e["var"] = np.where(full, np.clip(e["img"], 1e-6, None) / np.where(full, e["den"], 1), np.nan)
        e["mjd"] = float(np.mean(e["t"]))

    def stack(keys):
        num = np.zeros((N, N)); den = np.zeros((N, N))
        for k in keys:
            m = np.isfinite(ep[k]["img"]); num[m] += ep[k]["img"][m] * ep[k]["exp"]; den[m] += ep[k]["exp"]
        img = np.where(den > 0.5 * den.max(), num / np.where(den > 0, den, 1), np.nan)
        return dict(img=img, var=np.clip(img, 1e-6, None) / np.where(den > 0, den, np.inf),
                    exp=float(sum(ep[k]["exp"] for k in keys)), mjd=float(np.mean([ep[k]["mjd"] for k in keys])))

    pre = [k for k in ep if ep[k]["mjd"] < Time("2013-01-01").mjd]
    ref_k = [k for k in ep if Time("2013-01-01").mjd < ep[k]["mjd"] < SN_T0]
    sn_k = [k for k in ep if ep[k]["mjd"] >= SN_T0]
    if not ref_k:
        print("no clean reference for", f); continue
    R = stack(ref_k)
    cref = np.array([apsum(R["img"], R["var"], x, y)[0] for x, y in comp])
    fr_t, vr_t = apsum(R["img"], R["var"], xt, yt)

    def measure(E, label):
        fv = np.array([apsum(E["img"], E["var"], x, y) for x, y in comp])
        ok = np.isfinite(fv[:, 0]) & np.isfinite(cref) & (cref > 0.3 * fr_t) & (cref < 3 * fr_t)
        if ok.sum() < 15: return None
        a, b = np.polyfit(cref[ok], fv[ok, 0], 1)
        for _ in range(5):
            res = fv[ok, 0] - (a * cref[ok] + b)
            mm = np.abs(res) < 4 * 1.4826 * np.median(np.abs(res))
            a, b = np.polyfit(cref[ok][mm], fv[ok, 0][mm], 1)
        resid = (fv[:, 0] - (a * cref + b)) / a
        near = ok & (cref > 0.5 * fr_t) & (cref < 2 * fr_t)
        sig = 1.4826 * np.median(np.abs(resid[near] - np.median(resid[near])))
        ft, vt = apsum(E["img"], E["var"], xt, yt)
        if not np.isfinite(ft): return None
        dv = (ft - (a * fr_t + b)) / a
        err = max(np.sqrt(vt + vr_t) / a, sig)
        lim = max(dv, 0) + 3 * err
        mlim = -2.5 * np.log10(lim) + ZP_AB[f] - APCOR
        return dict(label=label, mjd=E["mjd"], date=Time(E["mjd"], format="mjd").iso[:10],
                    decyear=float(Time(E["mjd"], format="mjd").decimalyear), exptime=E["exp"],
                    in_window=bool(Time(2004.4, format="decimalyear").mjd <= E["mjd"] <= Time(2013.0, format="decimalyear").mjd),
                    sn2024ggi_era=bool(E["mjd"] >= SN_T0),
                    rate_ap3=float(ft), mag_ap3_AB=float(-2.5 * np.log10(ft) + ZP_AB[f]) if ft > 0 else None,
                    fit_slope=float(a), fit_offset=float(b), delta_rate=float(dv), delta_err=float(err),
                    delta_sigma=float(dv / err), poisson_err=float(np.sqrt(vt + vr_t) / a), comp_sigma=float(sig),
                    ncomp=int(near.sum()), lim3_mag_AB=float(mlim), lim3_absmag=float(mlim - MU - A[f]))

    rows = []
    for k in sorted(ep, key=lambda k: ep[k]["mjd"]):
        m = measure(ep[k], k)
        if m: m["n_snap"] = ep[k]["n"]; rows.append(m)
    st = {}
    if pre: st["2011-2012_stack"] = measure(stack(pre), "2011-2012 stack (" + ",".join(sorted(pre)) + ")")
    st["reference_2017-2024.3"] = dict(label="reference", obsids=sorted(ref_k), exptime=R["exp"],
                                       rate_ap3=float(fr_t), mag_ap3_AB=float(-2.5 * np.log10(fr_t) + ZP_AB[f]))
    if sn_k: st["2024+_SNera_stack"] = measure(stack(sn_k), "2024+ stack (SN 2024ggi era)")
    pre_rows = [r for r in rows if r["in_window"]]
    z = np.array([r["delta_sigma"] for r in pre_rows])
    zall = np.array([r["delta_sigma"] for r in rows])
    results["filters"][NAME[f]] = dict(
        n_snapshots=len(S), n_snapshots_used=int(sum(s["ok"] for s in S)), n_epochs=len(rows),
        epochs=rows, stacks=st,
        in_window_chi2=float(np.sum(z ** 2)) if len(z) else None, in_window_n=int(len(z)),
        in_window_p=float(stats.chi2.sf(np.sum(z ** 2), len(z))) if len(z) else None,
        in_window_max_sigma=float(np.max(z)) if len(z) else None,
        all_epochs_max_sigma=float(np.max(zall)) if len(zall) else None,
        all_epochs_min_sigma=float(np.min(zall)) if len(zall) else None,
        all_epochs_chi2=float(np.sum(zall ** 2)), all_epochs_n=int(len(zall)))
    print(NAME[f], json.dumps({k: v for k, v in st.items()}, indent=0, default=str)[:1500], flush=True)
    for r in rows:
        print(f"  {r['label']} {r['date']} exp={r['exptime']:.0f} d={r['delta_rate']:+.4f}+-{r['delta_err']:.4f} ({r['delta_sigma']:+.1f}s) lim={r['lim3_mag_AB']:.2f} M>{r['lim3_absmag']:.2f} {'W' if r['in_window'] else ''}{'SN' if r['sn2024ggi_era'] else ''}")
    np.save(os.path.join(HERE, f"cut_{f}_pre.npy"), stack(pre)["img"] if pre else np.zeros(1))
    np.save(os.path.join(HERE, f"cut_{f}_ref.npy"), R["img"])

with open(os.path.join(HERE, "uvot_results.json"), "w") as fh:
    json.dump(results, fh, indent=1, default=float)
print("A_lambda", A)
