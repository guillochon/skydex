"""ATLAS forced photometry: stacks per reference phase, control positions, gaps and injected flares.

Usage: python atlas_limits.py WORKDIR
WORKDIR/atlas/<name>.txt are the raw tables of the ATLAS forced server (difference images) for the
positions in POS below. Writes atlas_bins.csv (20-day stacks) and atlas_limits.json. Fluxes in microJy.
The baseline steps when ATLAS changes its reference image (MJD 58417 and 58882), so each phase has its own.
"""
import csv, json, os, sys
import numpy as np, pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
POS = dict(radio=(208.24703673, -21.69317152), galaxy=(208.24734829, -21.69333564), gal1=(208.291653, -21.666609),
           gal2=(208.357767, -21.679310), blank1=(208.206567, -21.651574), blank2=(208.282702, -21.664486))
PHASE = [57000, 58417, 58882, 70000]
W = 20.
VLASS1, VLASS2 = 58668, 59622                          # last 3 GHz non-detection, first 3 GHz detection


def load(fn):
    d = pd.read_csv(fn, sep=r"\s+")
    d.columns = [c.lstrip("#") for c in d.columns]
    n = len(d)
    d = d[(d.err == 0) & (d.duJy > 0) & (d.duJy < 60) & (d["chi/N"] < 4) & (d.mag5sig > 17.5)]
    return d.MJD.values, d.uJy.values.astype(float), d.duJy.values.astype(float), d.F.values, n


def stack(t, f, e, w=W):
    """Weighted mean per phase and w-day bin; error inflated by sqrt(chi2) if above 1; phase median removed."""
    out = []
    for i in range(3):
        k = (t > PHASE[i]) & (t <= PHASE[i + 1])
        if k.sum() < 5:
            continue
        b, inv = np.unique(np.floor((t[k] - 57000) / w), return_inverse=True)
        wt = e[k] ** -2
        S = np.bincount(inv, wt)
        m = np.bincount(inv, wt * f[k]) / S
        n = np.bincount(inv)
        c = np.bincount(inv, wt * (f[k] - m[inv]) ** 2) / np.maximum(n - 1, 1)
        mt = np.bincount(inv, t[k]) / n
        out.append(np.c_[mt, m - np.median(m), S ** -.5 * np.sqrt(np.maximum(1, c)), n])
    return np.concatenate(out)


def main(work):
    res, bins, D = {}, [], {}
    for name in POS:
        fn = f"{work}/atlas/{name}.txt"
        if not os.path.exists(fn):
            print("missing", name); continue
        t, f, e, F, n = load(fn)
        D[name] = (t, f, e, F)
        r = dict(rows=n, kept=len(t), first=float(t.min()), last=float(t.max()))
        for b in "co":
            q = stack(t[F == b], f[F == b], e[F == b])
            s = q[:, 1] / q[:, 2]
            j = np.argmax(s)
            r[b] = dict(bins=len(q), snr_std=round(float(s.std()), 2), max_snr=round(float(s[j]), 2), max_mjd=round(float(q[j, 0]), 1),
                        max_flux=round(float(q[j, 1]), 1), median_err=round(float(np.median(q[:, 2])), 2))
            bins += [dict(position=name, band=b, mjd=round(a[0], 2), flux=round(a[1], 2), err=round(a[2], 2), n=int(a[3])) for a in q]
        res[name] = r
        print(name, r)
    ctl = [res[k][b]["max_snr"] for k in res if k not in ("radio", "galaxy") for b in "co"]
    thr = max(5.0, max(ctl, default=0) + .01)
    res["threshold_snr"] = thr
    t, f, e, F = D["radio"]
    n = np.unique(np.floor(t))
    g = np.diff(n)
    res["gaps_over_20d"] = [(int(a), int(a + d)) for a, d in zip(n, g) if d > 20 and VLASS1 - 1300 < a < VLASS2]
    rng, inj = np.random.default_rng(5), {}
    for dur in (20, 50, 100, 200):                     # constant-flux flare in both bands, random start
        for mag in (18.5, 19., 19.5, 20., 20.5, 21.):
            fl, hit = 10 ** (-.4 * (mag - 23.9)), []
            for t0 in rng.uniform(57400, VLASS2 - dur, 300):
                on = (t >= t0) & (t < t0 + dur)
                hit.append(any((lambda q: (q[:, 1] / q[:, 2] > thr).any())(stack(t[F == b], (f + fl * on)[F == b], e[F == b])) for b in "co"))
            inj[f"{dur}d_{mag}"] = round(float(np.mean(hit)), 3)
    res["recovered_fraction"] = inj
    for d in (20, 50, 100, 200):
        print(d, "d", {m: inj[f"{d}d_{m}"] for m in (18.5, 19., 19.5, 20., 20.5, 21.)})
    print("threshold", thr, "gaps", res["gaps_over_20d"])
    json.dump(res, open(OUT + "/atlas_limits.json", "w", newline="\n"), indent=1)
    with open(OUT + "/atlas_bins.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, bins[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(bins)


if __name__ == "__main__":
    main(sys.argv[1])
