"""Stack the per-frame flux maps along the predicted track and rank the zero-offset score against decoy tracks (the same motion,
offset by 5-38" in the same images). No position or rate is searched: the score is read at exactly the predicted place.
    python stack.py MAPDIR out.json groups.json"""
import json, sys
import numpy as np
HALF, STEP = 40.0, 0.2
q = np.arange(-HALF, HALF + STEP / 2, STEP); N, E = np.meshgrid(q, q, indexing="ij"); RAD = np.hypot(E, N); c = len(q) // 2
CLIP = 6.0
SLIM = 0.5            # mask a pixel in a frame when the Legacy Surveys coadd has a static source above this fraction of the object's r flux


def score(frames, mapdir):
    A = np.zeros_like(RAD); B = np.zeros_like(RAD); n = np.zeros_like(RAD)
    for r in frames:
        z = np.load(f"{mapdir}/{r['name']}.npz"); f, e = z["f"].astype(float), z["e"].astype(float)
        m = 10 ** (-0.4 * (r["exp_mag"] - r["zp"]))
        ok = np.isfinite(f) & np.isfinite(e) & (e > 0) & (np.abs(f / np.where(e > 0, e, 1)) < CLIP + r["exp_sn"])   # drop bright static sources, same rule everywhere
        st = np.load(f"{mapdir}/static_{r['name']}.npz")["s"]; ok &= ~(st > SLIM * 10 ** (-0.4 * (r["r_mag"] - 22.5)))
        A += np.where(ok, f * m / e ** 2, 0); B += np.where(ok, m ** 2 / e ** 2, 0); n += ok
    Bm = np.max(B); good = B > 0.5 * Bm
    return np.where(good, A / np.sqrt(np.maximum(B, 1e-30)), np.nan), np.where(good, A / np.maximum(B, 1e-30), np.nan), n, float(np.sqrt(Bm))


def summary(frames, mapdir):
    S, R, n, ex = score(frames, mapdir)
    dec = (RAD > 5) & (RAD < 38) & np.isfinite(S); v = S[dec]
    lo, md = np.percentile(v, [15.87, 50])
    pk = np.where(RAD < 0.8, S, -99); p = np.unravel_index(np.nanargmax(pk), S.shape)
    return dict(n_frames=len(frames), n_used=int(n[c, c]), score=float(S[c, c]), expected=ex, rel_flux=float(R[c, c]), rel_flux_err=1 / ex, peak=float(S[p]), peak_off=[float(E[p]), float(N[p])],
                decoys=int(dec.sum()), decoys_ge=int((v >= S[c, c]).sum()), frac=float((v >= S[c, c]).mean()), decoy_median=float(md), decoy_sigma=float(md - lo),
                indep_decoys=int(np.pi * (38 ** 2 - 25) / (np.pi * 0.6 ** 2)), names=[r["name"] for r in frames])


def usable(r):
    return "err" not in r and r.get("lim5") and r.get("exp_mag") and np.isfinite(r["sn0"]) and r["exp_sn"] > 0.5


if __name__ == "__main__":
    import re
    out = {}
    for name, spec in json.load(open(sys.argv[3])).items():
        F = []
        for s in spec:
            f, _, pat = s.partition(":")
            F += [r for r in json.load(open(f)) if usable(r) and re.search(pat or ".", f"{r['date']} {r['band']} {r['filter']} {r['name']}")]
        if not F: print(name, "no frames"); continue
        o = out[name] = summary(F, sys.argv[1])
        print(f"{name:28s} n {o['n_used']}/{o['n_frames']} score {o['score']:.2f} expected {o['expected']:.1f} flux/pred {o['rel_flux']:.2f}+-{o['rel_flux_err']:.2f} peak {o['peak']:.2f} at {np.round(o['peak_off'],1)} decoys>= {o['decoys_ge']}/{o['decoys']} ({o['frac']:.1e}) decoy med {o['decoy_median']:.2f} sig {o['decoy_sigma']:.2f}")
    json.dump(out, open(sys.argv[2], "w"), indent=1)
