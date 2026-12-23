"""Position errors from planted sources: a point source of the measured flux is added to the flux map of each group at 300 blank places
(5-60" away, same offsets in every frame) and recovered exactly as the object was (peak within 0.8"). Also the mean residual of the Gaia
stars nearest the object, which would show a local distortion.
    python inject.py refit.json groups_astrom.json astrom.json MAPDIR out.json"""
import csv, json, math, os, sys
import numpy as np
import concurrent.futures as cf
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
import measure as M
G = json.load(open(sys.argv[2])); G["images"] = {k: os.path.expanduser(v) for k, v in G["images"].items()}; AST = json.load(open(sys.argv[3])); MD = sys.argv[4]
META = {k: {r["name"]: r for r in json.load(open(f"meas_{k}.json")) if "err" not in r} for k in ("cfht", "hsc")}
SKIP = ("124556", "124594", "124604")
def job(a):
    if a["name"].startswith("new 2017-07-30") or a["name"] in SKIP: return None
    kind = "cfht" if a["stn"] == "T14" else "hsc"; rng = np.random.default_rng(11); P = []; loc = []
    for n in a["frames"]:
        r = META[kind][n]; row = [x for x in csv.DictReader(open(G["ccds"][kind])) if n in (x.get("image"), x.get("visit"))][0]
        p = M.prep(f"{G['images'][kind]}/{row.get('path') or n + '.fits'}", kind, row, r["ra"], r["dec"], band=r["band"])
        K = fftconvolve(p["psf"], p["psf"][::-1, ::-1], mode="full") / (p["psf"] ** 2).sum(); st = np.load(f"{MD}/static_{n}.npz")["s"]
        P.append((p, r, K, st > 0.3 * 10 ** (-0.4 * (r["r_mag"] - 22.5))))
        x, y = (float(q) for q in p["w"].all_world2pix(r["ra"], r["dec"], 0)); s = p["stars"]; d = np.hypot(s[:, 0] - x + p["ox"], s[:, 1] - y + p["oy"]) * p["pix"]; j = np.argsort(d)[:6]
        loc.append(dict(frame=n, nstar=p["nstar"], radius_as=float(d[j].max()), mean_xy_as=s[j, 2:].mean(0).tolist(), sem_xy_as=(s[j, 2:].std(0, ddof=1) / math.sqrt(len(j))).tolist(), all_star_rms_as=float(np.sqrt((s[:, 2:] ** 2).mean()))))
    rel = 10 ** (-0.4 * (a["mag"] - P[0][1]["exp_mag"])); off = []; tries = 0
    while len(off) < 300 and tries < 6000:
        tries += 1; R, th = rng.uniform(5, 36), rng.uniform(0, 2 * math.pi); e0, n0 = R * math.cos(th), R * math.sin(th); A = B = 0; ok = True
        ie, in_ = int(round((e0 + 40) / .2)), int(round((n0 + 40) / .2))
        if any(st[in_ - 6:in_ + 7, ie - 6:ie + 7].any() for *_, st in P): continue
        se, sn = rng.uniform(-.1, .1, 2)                                                       # sub-pixel shift of the planted source
        for p, r, K, _ in P:
            ra, dec = r["ra"] + e0 / 3600 / math.cos(math.radians(r["dec"])), r["dec"] + n0 / 3600
            aa, dd, E, N = M.grid(ra, dec, 1.0, 0.04); f, e = M.sample(p, aa, dd); m = 10 ** (-0.4 * (r["exp_mag"] - r["zp"]))
            x, y = p["w"].all_world2pix(aa.ravel(), dd.ravel(), 0); xs, ys = p["w"].all_world2pix(ra + se / 3600, dec + sn / 3600, 0); c = K.shape[0] // 2
            f = f + rel * m * map_coordinates(K, [y - ys + c, x - xs + c], order=3).reshape(f.shape); A = A + f * m / e ** 2; B = B + m ** 2 / e ** 2
        S = A / np.sqrt(B)
        if not np.isfinite(S).all(): continue
        S = np.where(np.hypot(E, N) < 0.8, S, -99); k = np.unravel_index(S.argmax(), S.shape); off.append((E[k] - se, N[k] - sn, S[k]))
    o = np.array(off); d = np.hypot(o[:, 0], o[:, 1])
    lo, hi = np.percentile(o[:, :2], [15.87, 84.13], axis=0); mine = math.hypot(*a["off_as"])
    return dict(name=a["name"], n=len(o), snr_med=float(np.median(o[:, 2])), sig68_as=float(((hi - lo) / 2).mean()), rms_as=float(np.sqrt((o[:, :2] ** 2).mean())), formal_as=a["sig_as"], object_off_as=mine, frac_as_far=float((d >= mine).mean()), local=loc)
if __name__ == "__main__":
    with cf.ProcessPoolExecutor(4) as ex: out = [x for x in ex.map(job, AST) if x]
    json.dump(out, open(sys.argv[5], "w"), indent=1)
    for o in out: print(f"{o['name']:24s} n {o['n']} S/N {o['snr_med']:.1f} sig68 {o['sig68_as']:.3f} rms {o['rms_as']:.3f} formal {o['formal_as']:.3f} | object off {o['object_off_as']:.2f}, planted this far {o['frac_as_far']:.3f} | nearest stars", *(f"{np.round(l['mean_xy_as'],3)}+-{np.round(l['sem_xy_as'],3)}" for l in o["local"][:3]))
