"""Coverage table: every archival image measured at the predicted position, with its 5-sigma PSF depth, the
predicted magnitude in its band, the expected and measured forced-photometry S/N, and the verdict.

    python coverage.py <fit.npz> <decam_meas.json> <mosaic2009.json> <mosaic_depth.txt> <mpc_resid.csv> <nsc_check.json> <out.csv>

Band offsets from the parent finding's photometry (V - r = 0.37, g - r = 1.05); r - i = 0.40, r - z = 0.60,
r - Y = 0.70 and G - V = -0.25 (used for the Mosaic VR frames, calibrated on Gaia G) are assumed TNO-like colours.
"""
import csv, json, math, os, sys
import numpy as np
from astropy.time import Time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orb

H_V = 4.01
OFF = dict(g=1.05 - 0.37, r=-0.37, i=-0.77, z=-0.97, Y=-1.07, G=-0.25)


def vpred(fit, utc, stn):
    d = np.load(fit)
    t = Time([utc], scale="utc")
    X = orb.propagate(d["state"][None, :], float(d["t0"]), t.tdb.jd)
    P = orb.observer_bary(t, stn)
    ra, dec, delta = orb.astrometric(X, P)
    sun, _ = orb.body_bary("sun", t.tdb.jd)
    xs = X[0, 0, :3] - sun[:, 0]
    r = np.linalg.norm(xs)
    rho = X[0, 0, :3] - P[0]
    alpha = math.degrees(math.acos(np.dot(xs, rho) / r / np.linalg.norm(rho)))
    return float(orb.v_mag(H_V, r, delta[0, 0], alpha))


def main():
    fit, dj, mj, mdepth, resid, nscj, out = sys.argv[1:8]
    used = {r["utc"][:19] for r in csv.DictReader(open(resid))}
    nsc = {n["utc"][:19]: n for n in json.load(open(nscj))}
    depth = {}
    for line in open(mdepth):
        p = line.split()
        if p and p[0].startswith("ct"):
            depth[p[0]] = (float(p[3]), float(p[p.index("depth") + 2]))
    rows = []
    for m in json.load(open(dj)):
        V = vpred(fit, m["utc_mid"], "W84")
        mp = V + OFF[m["band"]] if m["band"] in OFF else None
        fs = m["forced"]["snr"] if m["forced"] else None
        exp_snr = 5 * 10 ** (-0.4 * (mp - m["depth5"])) if (mp and m["depth5"]) else None
        key = m["utc_mid"][:19]
        in_mpc = any(abs((Time(key) - Time(u)).sec) < 3 for u in used)
        n = nsc.get(key, {})
        mover = [h for h in n.get("hits", []) if int(h["ndet"]) == 1 and h["sep_arcsec"] < 1.0]
        star = [h for h in n.get("hits", []) if int(h["ndet"]) > 2 and h["sep_arcsec"] < 1.5]
        if in_mpc:
            verdict = "already in MPC (skydex discovery arc)"
        elif exp_snr is not None and exp_snr < 3:
            verdict = "too shallow (expected S/N < 3)"
        elif star or (m.get("template") and m["template"].get("snr") and m["template"]["snr"] > 5):
            verdict = "blended with a static source (NSC/Legacy Surveys)"
        elif fs is not None and fs >= 5:
            verdict = "candidate"
        else:
            verdict = "not detected at S/N >= 5"
        rows.append(dict(utc_mid=m["utc_mid"][:19], instrument="DECam", file=m["file"], ccd=m["ccd"], band=m["band"],
                         exptime_s=m["exptime"], depth5=m["depth5"], V_pred=V, mag_pred=mp, snr_expected=exp_snr,
                         snr_forced=fs, decoy_frac_ge=m["decoy_frac_ge_forced"],
                         nsc_mover_within_1as=len(mover), nsc_static_within_1p5as=len(star), verdict=verdict))
    for m in json.load(open(mj)):
        V = vpred(fit, m["utc_mid"], "807")
        mp = V + OFF["G"]
        zp, d5 = depth.get(m["frame"], (None, None))
        exp_snr = 5 * 10 ** (-0.4 * (mp - d5)) if d5 else None
        fs = m["forced"]["snr"] if m["forced"] else None
        verdict = ("too shallow (expected S/N < 3)" if exp_snr is not None and exp_snr < 3
                   else ("candidate" if fs and fs >= 5 else "not detected at S/N >= 5"))
        rows.append(dict(utc_mid=m["utc_mid"][:19], instrument="Mosaic-II (CTIO 4m), raw, reduced here",
                         file=m["frame"] + ".fits.fz", ccd="im6", band="VR (cal. to Gaia G)", exptime_s=m["exptime"],
                         depth5=d5, V_pred=V, mag_pred=mp, snr_expected=exp_snr, snr_forced=fs,
                         decoy_frac_ge=float(np.mean(np.array(m["decoy_snr"]) >= fs)) if fs is not None else None,
                         nsc_mover_within_1as="", nsc_static_within_1p5as="", verdict=verdict))
    rows.sort(key=lambda r: r["utc_mid"])
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in r.items()})
    for r in rows:
        print(r["utc_mid"], r["instrument"][:9], r["band"][:2], r["exptime_s"], r["depth5"] and round(r["depth5"], 2),
              round(r["mag_pred"], 2), r["snr_expected"] and round(r["snr_expected"], 1),
              r["snr_forced"] and round(r["snr_forced"], 1), r["verdict"])


if __name__ == "__main__":
    main()
