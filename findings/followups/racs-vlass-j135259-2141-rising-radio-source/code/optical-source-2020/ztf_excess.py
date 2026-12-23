"""March-July 2020 ZTF stack minus the stack of all other seasons, at the radio position and at sky positions.

Usage: python ztf_excess.py WORKDIR  (after ztf_seasons.py). Writes ztf_excess.json. Fluxes in microJy.
"""
import json, os, sys
import numpy as np

z = np.load(sys.argv[1] + "/ztf_controls.npz")
F, t, b, s, ns = z["F"], z["t"], z["b"], z["s"], int(z["ns"])
out = {}
for band in ("zg", "zr"):
    def st(k):
        return np.nansum(F[k] / s[k, None] ** 2, 0) / np.nansum(np.isfinite(F[k]) / s[k, None] ** 2, 0)
    on, off = (b == band) & (t > 58905) & (t < 59060), (b == band) & ((t < 58849) | (t > 59214))
    d = st(on) - st(off)
    sky = d[1:ns + 1]
    out[band] = dict(n_on=int(on.sum()), n_off=int(off.sum()), excess=round(float(d[0]), 2), sky_scatter=round(float(1.4826 * np.median(abs(sky - np.median(sky)))), 2),
                     sky_at_or_above=int((sky >= d[0]).sum()), n_sky=ns)
print(out)
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/ztf_excess.json", "w", newline="\n"), indent=1)
