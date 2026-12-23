"""How much freedom each step of the linkage left: fit some seasons, predict the others (needs >= 2 seasons or 2017 alone).
    python stage_tests.py positions.csv stage_tests.json"""
import json, sys
import numpy as np
import orbit as O
o = O.load(sys.argv[1]); y = np.array([n[:4] for n in o["night"]]); res = {}
for use in (["2017"], ["2011", "2017"], ["2006", "2017"], ["2017", "2020"], ["2006", "2011", "2017"]):
    m = np.isin(y, use)
    s, C, c2, _ = O.fit(o, m)
    el = O.elements(s)
    for yy in sorted(set(y) - set(use)):
        k = np.where(y == yy)[0][:1]
        ra, dec, J = O.predict(s, o["t"][k], o["stn"][k], True)
        P = J[0] @ C @ J[0].T; w, v = np.linalg.eigh(P)
        off = O.resid({q: o[q][k] for q in ("ra", "dec")}, ra, dec)[0]
        pr = v.T @ off
        area3 = np.pi * 9 * np.sqrt((w[0] + .1**2) * (w[1] + .1**2)) / 3600
        res["+".join(use) + "->" + yy] = dict(a=el["a"], sig_major_as=w[1]**.5, sig_minor_as=w[0]**.5, off_major_as=pr[1], off_minor_as=pr[0], area_3sigma_arcmin2=area3)
        print(use, "->", yy, f"a {el['a']:.0f} ellipse {w[1]**.5:.2f} x {w[0]**.5:.3f}  offset along {pr[1]:.2f} across {pr[0]:.3f}  3sig area {area3:.4f} arcmin2")
json.dump(res, open(sys.argv[2], "w"), indent=1)
