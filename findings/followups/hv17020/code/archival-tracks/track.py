"""Predicted track with uncertainties; magnitudes from the entry's mean photometry (r 24.9, g 25.3, i 24.7, z 24.0 near r=57.4 AU).
    python track.py refit.json track.csv [START END STEP]"""
import csv, json, sys
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import nbody as NB, orbit as O
MAG = dict(u=26.6, g=25.3, r=24.9, i=24.7, z=24.0, Y=24.0, V=25.1)     # at DREF
DREF = 5 * np.log10(57.4 * 57.0)

def ephem(fit, t, stn="500"):
    t = Time(t); s = np.array(fit["state"]); C = np.array(fit["cov"])
    ra, dec, J = O.predict(s, t, stn, True)
    P = np.einsum("tij,jk,tlk->til", J, C, J)
    ob = NB.observer_bary(t, stn)
    d, _ = NB.model_radec(s, O.EPOCH, t, ob)
    sun = get_body_barycentric("sun", t).xyz.to_value("au").T
    delta = np.linalg.norm(d, axis=1); r = np.linalg.norm(d + ob - sun, axis=1); es = np.linalg.norm(ob - sun, axis=1)
    el = np.degrees(np.arccos(np.clip((es**2 + delta**2 - r**2) / (2 * es * delta), -1, 1)))
    return ra, dec, P, r, delta, el, 5 * np.log10(r * delta) - DREF

if __name__ == "__main__":
    fit = json.load(open(sys.argv[1]))
    a, b, st = (sys.argv[3:6] + ["2000-01-01", "2027-01-01", "10"][len(sys.argv[3:6]):])
    t = Time(np.arange(Time(a).mjd, Time(b).mjd, float(st)), format="mjd", scale="utc")
    ra, dec, P, r, D, el, dm = ephem(fit, t)
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.writer(f); w.writerow("date mjd ra dec sig_major_as sig_minor_as r_au delta_au elong r_mag".split())
        for k in range(len(t)):
            e = np.sqrt(np.linalg.eigvalsh(P[k]))
            w.writerow([t[k].isot[:10], t[k].mjd, f"{ra[k]:.6f}", f"{dec[k]:.6f}", f"{e[1]:.3f}", f"{e[0]:.3f}", f"{r[k]:.3f}", f"{D[k]:.3f}", f"{el[k]:.1f}", f"{MAG['r']+dm[k]:.2f}"])
