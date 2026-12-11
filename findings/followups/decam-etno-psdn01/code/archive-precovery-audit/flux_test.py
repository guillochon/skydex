"""Brightness test of the DECam measurements: forced PSF flux at the predicted position divided by the flux expected
from the skydex absolute magnitudes (H_g 7.58, H_r 7.15, H_i 6.90, H_z 6.42; HG, G = 0.15) and the geometry.
A real body gives ratio ~1 in the exposures that the discovery did not use, as in the 12 it did.

    python flux_test.py TRACK.npz MEAS.json OUT.json
"""
import json, math, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackeph as T
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

HB = dict(g=7.58, r=7.15, i=6.90, z=6.42)
trk = T.Track(sys.argv[1])
rows = []
for r in json.load(open(sys.argv[2])):
    if r.get("status") != "measured":
        continue
    jd, obs, pv, ra, dec, delta = trk.radec([r["utc_mid"]], "W84")
    sun = get_body_barycentric("sun", Time(jd, format="jd", scale="tdb")).xyz.to_value("au").T[0]
    rh = float(np.linalg.norm(pv[0, 0, :3] - sun)); de = float(delta[0, 0]); ro = float(np.linalg.norm(obs[0] - sun))
    al = math.degrees(math.acos((rh ** 2 + de ** 2 - ro ** 2) / (2 * rh * de)))
    mpred = T.O.v_mag(HB[r["band"]], rh, de, al)
    fpred = 10 ** (-0.4 * (mpred - r["zp"]))
    ratio, err = r["forced_flux"] / fpred, r["forced_noise"] / fpred
    near = min(x for x in (r.get("nearest_gaia_arcsec"), r.get("nearest_ps1_arcsec"), 99) if x is not None)
    flag = "known" if r["known"] else ("static_blend" if (near < 3.0 or r["source_mask_at_target"]) else
                                       ("star_within_6" if near < 6.0 else "clean"))
    rows.append(dict(expnum=r["expnum"], utc=r["utc_mid"][:19], band=r["band"], exptime=r["exptime"], known=r["known"],
                     flag=flag, nearest_src_arcsec=near, mag_pred=mpred, depth5=r["depth5"], snr=r["snr_forced"],
                     expected_snr=fpred / r["forced_noise"], ratio=ratio, ratio_err=err))


def wmean(sel):
    if not sel:
        return None
    w = np.array([1 / x["ratio_err"] ** 2 for x in sel]); v = np.array([x["ratio"] for x in sel])
    m = float(np.sum(w * v) / w.sum()); e = float(1 / math.sqrt(w.sum()))
    chi2_1 = float(np.sum(w * (v - 1) ** 2))
    return dict(n=len(sel), ratio=m, err=e, z_from_1=(m - 1) / e, z_from_0=m / e, chi2_vs_1=chi2_1)


groups = {"known (12 skydex detections)": [x for x in rows if x["flag"] == "known"],
          "new, clean": [x for x in rows if x["flag"] == "clean"],
          "new, star 3-6 arcsec away": [x for x in rows if x["flag"] == "star_within_6"],
          "new, clean + star 3-6": [x for x in rows if x["flag"] in ("clean", "star_within_6")]}
res = dict(rows=rows, groups={k: wmean(v) for k, v in groups.items()})
Path(sys.argv[3]).write_text(json.dumps(res, indent=1))
for x in rows:
    print(f"{x['utc']} {x['band']} {x['exptime']:5.0f}s {x['expnum']:>8} {x['flag']:14s} pred {x['mag_pred']:.2f} d5 {x['depth5']:.2f} "
          f"S/N {x['snr']:+.2f} (exp {x['expected_snr']:.2f}) ratio {x['ratio']:+.2f}+-{x['ratio_err']:.2f}")
for k, v in res["groups"].items():
    print(k, v)
