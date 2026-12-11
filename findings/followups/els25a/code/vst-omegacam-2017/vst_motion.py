"""Motion check: a 2-D Gaussian (FWHM fixed to the exposure's seeing) fitted near the predicted place in each
single-exposure residual stamp in the object frame (vst_phot.py *_stacks.npz). A real mover following the prediction
gives the same offset in every exposure; a static source would drift by minus the predicted motion
(the predicted motion between first and last exposure is printed).
python vst_motion.py PREFIX"""
import json, math, sys
import numpy as np
from scipy.optimize import curve_fit

P = sys.argv[1]
S = np.load(P + "_stacks.npz")
o = json.load(open(P + ".json"))
g = float(S["grid"])
singles = S["singles"]
n = singles.shape[1] // 2
m = 15
yy, xx = np.mgrid[-m:m + 1, -m:m + 1]
out = []
for k, (st, ex) in enumerate(zip(singles, o["exposures"])):
    cut = st[n - m:n + m + 1, n - m:n + m + 1]
    sd = ex["fwhm_arcsec"] / g / 2.3548

    def f(xy, A, x0, y0, b):
        X, Y = xy
        return (A * np.exp(-((X - x0) ** 2 + (Y - y0) ** 2) / (2 * sd * sd)) + b).ravel()
    ok = np.isfinite(cut)
    p, C = curve_fit(lambda xy, *a: f(xy, *a)[ok.ravel()], (xx, yy), cut.ravel()[ok.ravel()], p0=[cut[m - 2:m + 3, m - 2:m + 3].max(), 0, 0, 0])
    out.append(dict(file=ex["file"], mjd_mid=ex["mjd_mid"], dE=float(-p[1] * g), dN=float(p[2] * g),
                    eE=float(math.sqrt(C[1, 1]) * g), eN=float(math.sqrt(C[2, 2]) * g), amp=float(p[0])))
    print(out[-1])
dE = np.array([x["dE"] for x in out]); dN = np.array([x["dN"] for x in out])
t = np.array([x["mjd_mid"] for x in out])
ra = np.array([x["ra_pred"] for x in o["exposures"]]); de = np.array([x["dec_pred"] for x in o["exposures"]])
mvE = (ra[-1] - ra[0]) * math.cos(math.radians(de[0])) * 3600
mvN = (de[-1] - de[0]) * 3600
sE = np.polyfit(t - t.mean(), dE, 1)[0] / 24
sN = np.polyfit(t - t.mean(), dN, 1)[0] / 24
res = dict(per_exposure=out, scatter_E=float(dE.std()), scatter_N=float(dN.std()),
           predicted_motion_first_to_last_arcsec=[float(mvE), float(mvN)],
           predicted_rate_arcsec_h=[float(mvE / ((t[-1] - t[0]) * 24)), float(mvN / ((t[-1] - t[0]) * 24))],
           residual_rate_arcsec_h=[float(sE), float(sN)])
json.dump(res, open(P + "_motion.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "per_exposure"}, indent=1))
