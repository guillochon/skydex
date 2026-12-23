"""Positions from frame groups: the peak of the matched-filter score on a 0.02" grid within 0.8" of the prediction, i.e. the
maximum-likelihood position for a known PSF. Error = sqrt(2) sigma_PSF / S/N per axis plus the Gaia tie, in quadrature.
A group is moved to one time by the fitted orbit's own motion (hours at most).
    python astrometry.py refit.json groups_astrom.json out.json     (paths and kinds in the groups file)"""
import csv, json, math, os, re, sys
import numpy as np
import measure as M, track as T
from astropy.time import Time
from maps import STN
fit = json.load(open(sys.argv[1])); G = json.load(open(sys.argv[2])); G["images"] = {k: os.path.expanduser(v) for k, v in G["images"].items()}; cache = {}
def frames(spec):
    f, _, pat = spec.partition(":"); kind = re.search("meas_(\\w+)", f).group(1)
    return [(kind, r) for r in json.load(open(f)) if "err" not in r and np.isfinite(r["sn0"]) and r["exp_sn"] and re.search(pat or ".", f"{r['date']} {r['band']} {r['filter']} {r['name']}")]
out = []
for name, spec in G["groups"].items():
    F = [x for s in spec for x in frames(s)]
    A = B = 0; mids = []; fw = []; tie = []; w = []
    for kind, r in F:
        key = r["name"]
        if key not in cache:
            row = [x for x in csv.DictReader(open(G["ccds"][kind])) if key in (x.get("image"), x.get("visit"), x.get("file", "").split("_ooi")[0])][0]
            cache[key] = M.prep(f"{G['images'][kind]}/{row.get('path') or key + '.fits'}", kind, row, r["ra"], r["dec"], band=r["band"])
        p = cache[key]; a, d, E, N = M.grid(r["ra"], r["dec"], 1.4, 0.02); f, e = M.sample(p, a, d); m = 10 ** (-0.4 * (r["exp_mag"] - r["zp"]))
        A = A + f * m / e ** 2; B = B + m ** 2 / e ** 2; c = f.shape[0] // 2
        mids.append(r["mid"]); fw.append(p["fwhm"]); tie.append(np.hypot(*p["tie_rms"]) / math.sqrt(2 * p["nstar"])); w.append(m ** 2 / e[c, c] ** 2)
    S = A / np.sqrt(B); S = np.where(np.hypot(E, N) < 0.8, S, -99); k = np.unravel_index(np.nanargmax(S), S.shape); w = np.array(w) / np.sum(w)
    t = float(np.dot(w, mids)); ra, dec, P, *_ , dm = T.ephem(fit, Time([t], format="mjd", scale="utc"), STN[F[0][0]])
    de, dn = float(E[k]), float(N[k]); sn = float(S[k]); fwhm = float(np.dot(w, fw)); s = math.hypot(math.sqrt(2) * fwhm / 2.355 / sn, float(np.mean(tie)))
    fl, bs = float(A[k] / B[k]), F[0][1]["band"]
    o = dict(name=name, stn=STN[F[0][0]], utc=Time(t, format="mjd").isot[:23] + "Z", n=len(F), snr=sn, score0=float(S[c, c]), fwhm=fwhm, off_as=[de, dn], sig_as=s, ra=float(ra[0] + de / 3600 / math.cos(math.radians(dec[0]))), dec=float(dec[0] + dn / 3600),
             band=bs, mag=F[0][1]["exp_mag"] - 2.5 * math.log10(fl) if fl > 0 else None, mag_err=1.0857 / sn, frames=[r["name"] for _, r in F])
    out.append(o); print(f"{name:26s} {o['utc'][:19]} n{o['n']} S/N {sn:.1f} (pred spot {o['score0']:.1f}) off {de:+.2f} {dn:+.2f} sig {s:.3f} {bs} {o['mag'] and round(o['mag'],2)}+-{o['mag_err']:.2f}", flush=True)
json.dump(out, open(sys.argv[3], "w"), indent=1)
