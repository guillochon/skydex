"""Flux and noise maps in offset coordinates about the prediction, one .npz per frame: +-40" at 0.2".
    python maps.py refit.json {cfht|hsc|decam} ccds.csv IMAGE_DIR OUT_DIR"""
import csv, json, os, sys, warnings, concurrent.futures as cf
import numpy as np
from astropy.time import Time
import measure as M, track as T
warnings.simplefilter("ignore")
HALF, STEP = 40.0, 0.2
BAND = {"G.MP9401": "g", "R.MP9601": "r", "Z.MP9801": "z", "I.MP9702": "i", "HSC-g": "g", "HSC-r2": "r", "HSC-i2": "i", "HSC-z": "z", "HSC-Y": "Y", "HSC-G": "g", "HSC-R2": "r", "HSC-I2": "i", "HSC-Z": "z", "VR": "V", "N540": "V", "N708": "i"}
STN = dict(cfht="T14", hsc="T09", decam="W84")
def job(a):
    fit, kind, r, D, O_ = a
    name = r.get("image") or r.get("visit") or r["file"].split("_ooi")[0]
    path = f"{D}/{r['path'] if r.get('path') else name + '.fits'}"
    if not os.path.exists(path): return dict(name=name, err="no file")
    try:
        mid = M.load(path, kind, r)[2]
        ra, dec, P, *_ , dm = T.ephem(fit, Time([mid], format="mjd", scale="utc"), STN[kind])
        ra, dec = float(ra[0]), float(dec[0]); b = BAND.get(r["filter"], r["filter"])
        p = M.prep(path, kind, r, ra, dec, band=b)
        if "err" in p: return dict(name=name, err=p["err"])
        A, D_, E, N = M.grid(ra, dec, HALF, STEP); f, e = M.sample(p, A, D_)
        np.savez_compressed(f"{O_}/{name}.npz", f=f.astype("f4"), e=e.astype("f4"))
        c = f.shape[0] // 2; k = int(1.0 / STEP); s = (f / e)[c - k:c + k + 1, c - k:c + k + 1]; q = np.unravel_index(np.nanargmax(s), s.shape) if np.isfinite(s).any() else (k, k)
        lm = T.MAG[b] + float(dm[0]) if b in T.MAG else None
        return dict(name=name, date=Time(mid, format="mjd").isot[:19], mid=mid, band=b, filter=r["filter"], exp=p["exp"], fwhm=round(p["fwhm"], 2), nstar=p["nstar"], zp=p["zp"], zp_sd=p["zp_sd"], tie_rms=p["tie_rms"], sn_scale=p["sn_scale"], lim5=p["lim5"], exp_mag=lm, r_mag=T.MAG['r'] + float(dm[0]),
                    exp_sn=5 * 10 ** (-0.4 * (lm - p["lim5"])) if lm and p["lim5"] else None, ra=ra, dec=dec, sig=[float(P[0, 0, 0] ** .5), float(P[0, 1, 1] ** .5)], sn0=float(f[c, c] / e[c, c]), f0=float(f[c, c]), e0=float(e[c, c]),
                    peak=float(s[q]), peak_off=[round(float(q[1] - k) * STEP, 2), round(float(q[0] - k) * STEP, 2)])
    except Exception as ex:
        return dict(name=name, err=repr(ex)[:200])
if __name__ == "__main__":
    fit = json.load(open(sys.argv[1])); kind = sys.argv[2]; O_ = sys.argv[5]; os.makedirs(O_, exist_ok=True)
    R = [r for r in csv.DictReader(open(sys.argv[3])) if r["status"] in ("ok", "on CCD")]
    with cf.ProcessPoolExecutor(4) as ex: out = list(ex.map(job, [(fit, kind, r, sys.argv[4], O_) for r in R]))
    json.dump(out, open(f"meas_{kind}.json", "w"), indent=1)
    for r in out:
        if "err" in r: print(r["name"], "ERR", r["err"]); continue
        print(r["name"], r["date"], r["band"], r["exp"], "fwhm", r["fwhm"], "n*", r["nstar"], "tie", np.round(r["tie_rms"], 3), "sc %.2f" % r["sn_scale"], "lim5 %.2f" % (r["lim5"] or 0), "mag", r["exp_mag"] and round(r["exp_mag"], 2), "expSN %.1f" % (r["exp_sn"] or 0), "| SN0 %.1f peak %.1f" % (r["sn0"], r["peak"]), r["peak_off"])
