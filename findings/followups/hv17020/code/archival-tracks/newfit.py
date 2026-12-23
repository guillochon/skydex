"""Refit with the new positions.   python newfit.py ../../../../code/hv17020/positions.csv astrom.json newfit.json"""
import json, sys
import numpy as np
from astropy.time import Time
import orbit as O
o = O.load(sys.argv[1]); A = [a for a in json.load(open(sys.argv[2])) if a["name"].startswith("new") and a["snr"] >= 4.5 and "07-30" not in a["name"]]     # 2017-07-30 (124556) is pulled onto a catalogued neighbour
# Error floor: my own positions on the published frames (neighbour-contaminated 124594 and 124604 left out) scatter about the published orbit
# by more than photon noise. The floor that makes their chi2 per degree of freedom 1 is added in quadrature to every new position.
K = [a for a in json.load(open(sys.argv[2])) if not a["name"].startswith("new") and a["name"] not in ("124594", "124604")]
ko = np.array([a["off_as"] for a in K]); ks = np.array([a["sig_as"] for a in K])[:, None]
g = np.linspace(0, .3, 3001); FLOOR = float(g[np.argmin([abs((ko ** 2 / (ks ** 2 + f * f)).mean() - 1) for f in g])])
print(f"control: {len(K)} published frames re-measured, rms {np.sqrt((ko**2).mean()):.3f} arcsec per axis, photon-only chi2/N {(ko**2/ks**2).mean():.2f}, floor {FLOOR:.3f}")
for a in A: a["sig_as"] = float(np.hypot(a["sig_as"], FLOOR))
def cat(o, A):
    return dict(id=o["id"] + [a["name"] for a in A], t=Time(np.r_[o["t"].mjd, [Time(a["utc"][:-1], scale="utc").mjd for a in A]], format="mjd", scale="utc"), stn=np.r_[o["stn"], [a["stn"] for a in A]],
                ra=np.r_[o["ra"], [a["ra"] for a in A]], dec=np.r_[o["dec"], [a["dec"] for a in A]], sra=np.r_[o["sra"], [a["sig_as"] for a in A]], sdec=np.r_[o["sdec"], [a["sig_as"] for a in A]], night=np.r_[o["night"], [a["utc"][:10] for a in A]])
n = cat(o, A); res = dict(floor_as=FLOOR, control_rms_as=float(np.sqrt((ko ** 2).mean())), new=[{k: a[k] for k in ("name", "utc", "stn", "ra", "dec", "sig_as", "snr", "band", "mag", "mag_err", "frames", "off_as")} for a in A])
stack = np.array([i.startswith("HV17020_2020") for i in n["id"]])
# The same from my own positions only (published frames re-measured, neighbour-contaminated ones left out, plus the new ones): no position of the entry is used.
for a in K: a["sig_as"] = float(np.hypot(a["sig_as"], FLOOR))
e0 = {k: (v[:0] if not isinstance(v, list) else []) for k, v in o.items()}; own = cat(e0, K + A); nk = len(K)
off2 = np.array(["06-27" in i or "08-27" in i for i in own["id"]])
for tag, d, m in (("own positions, all", own, np.ones(nk + len(A), bool)), ("own, without 06-27 and 08-27", own, ~off2)):
    s, C, c2, r = O.fit(d, m); e, x = O.elements(s), O.element_errors(s, C); N = int(m.sum()); ra, dec = O.predict(s, d["t"], d["stn"]); rr = O.resid(d, ra, dec)
    res[tag] = dict(n=N, bary=e, sigma=x, chi2=c2, dof=2 * N - 6, rms_1d=float(np.sqrt((r ** 2).mean())), residuals={i: q.tolist() for i, q in zip(d["id"], rr)})
    print(f"{tag:28s} n {N} a {e['a']:.2f}+-{x['a']:.2f} q {e['q']:.4f}+-{x['q']:.4f} i {e['i']:.4f} chi2 {c2:.1f}/{2*N-6} rms {res[tag]['rms_1d']:.3f}")
for tag, m in (("published 17", np.arange(len(n["ra"])) < 17), ("published + new", np.ones(len(n["ra"]), bool)), ("no May 2020 stacks, + new", ~stack), ("single exposures only 15", (np.arange(len(n["ra"])) < 17) & ~stack)):
    s, C, c2, r = O.fit(n, m); e, x = O.elements(s), O.element_errors(s, C); N = int(m.sum())
    ra, dec = O.predict(s, n["t"], n["stn"]); rr = O.resid(n, ra, dec)
    res[tag] = dict(n=N, state=s.tolist(), cov=C.tolist(), epoch_jd_tdb=O.EPOCH, bary=e, sigma=x, chi2=c2, dof=2 * N - 6, rms_1d=float(np.sqrt((r ** 2).mean())), residuals={i: q.tolist() for i, q in zip(n["id"], rr)})
    print(f"{tag:28s} n {N} a {e['a']:.2f}+-{x['a']:.2f} q {e['q']:.4f}+-{x['q']:.4f} e {e['e']:.5f} i {e['i']:.4f} Q {e['Q']:.0f} chi2 {c2:.1f}/{2*N-6} rms {res[tag]['rms_1d']:.3f}")
for i, q in list(res["published 17"]["residuals"].items())[17:]: print("  from published orbit:", i, np.round(q, 3), " from new fit:", np.round(res["published + new"]["residuals"][i], 3), " sigma", round(A[[a["name"] for a in A].index(i)]["sig_as"], 3))
json.dump(res, open(sys.argv[3], "w"), indent=1)
json.dump(dict(epoch_jd_tdb=O.EPOCH, state=res["published + new"]["state"], cov=res["published + new"]["cov"]), open("newfit_state.json", "w"), indent=1)
