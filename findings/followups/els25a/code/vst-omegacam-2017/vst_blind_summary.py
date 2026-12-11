"""Summary of the blind scan (vst_phot.py with BLIND_TRACK): keep the grid points whose place has no Legacy Surveys
DR10 source brighter than 23.0 (same band) within 4" (the prediction passes this test), and report the strongest
signal overall and the strongest one more than 1.5" from the full-fit prediction.
python vst_blind_summary.py PREFIX band"""
import json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from forced import ls_cat

P, band = sys.argv[1], sys.argv[2]
o = json.load(open(P + ".json"))
e0 = o["exposures"][0]
ra0, de0 = e0["ra_pred"], e0["dec_pred"]
cat = [c for c in ls_cat(ra0, de0, 2.0 / 60) if c["flux"].get(band, 0) > 10 ** (-0.4 * (23.0 - 22.5))]
bE = np.array([(c["ra"] - ra0) * math.cos(math.radians(de0)) * 3600 for c in cat])
bN = np.array([(c["dec"] - de0) * 3600 for c in cat])
pts = o["blind_scan"]["points"]
for p in pts:
    p["clean"] = bool(np.hypot(bE - p["dE"], bN - p["dN"]).min() > 4)
clean = [p for p in pts if p["clean"]]
best = max(clean, key=lambda p: p["snr"])
far = [p for p in clean if math.hypot(p["along"], p["across"]) > 1.5]
best_far = max(far, key=lambda p: p["snr"])
s = np.array([p["snr"] for p in clean])
summ = dict(n_points=len(pts), n_clean=len(clean), best=best, best_beyond_1p5=best_far,
            n_beyond_1p5_ge_5=int(sum(p["snr"] >= 5 for p in far)), clean_snr_mad=float(1.4826 * np.median(np.abs(s - np.median(s)))),
            region_along_arcsec=[min(p["along"] for p in pts), max(p["along"] for p in pts)],
            region_across_arcsec=[min(p["across"] for p in pts), max(p["across"] for p in pts)],
            sigma_major_2025only=o["blind_scan"]["sigma_major"], clone_along_mean=o["blind_scan"]["clone_along_mean"])
o["blind_scan"]["clean_summary"] = summ
Path(P + ".json").write_text(json.dumps(o, indent=1))
print(json.dumps(summ, indent=1))

# profile for the figure: highest S/N among clean places at each along-track offset
prof = {}
for p in clean:
    k = round(p["along"], 1)
    prof[k] = max(prof.get(k, -99), p["snr"])
Path(P + "_blind_profile.csv").write_text("along_arcsec,max_snr_clean\n" + "".join(f"{k:.1f},{v:.3f}\n" for k, v in sorted(prof.items())))
slim = {k: v for k, v in o.items() if k != "blind_scan"}
slim["blind_scan"] = {k: v for k, v in o["blind_scan"].items() if k != "points"}
Path(P + "_summary.json").write_text(json.dumps(slim, indent=1))
