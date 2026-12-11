"""ASAS-SN Sky Patrol V3 light curve of ASASSN-21js, binned to 30-day medians.

Downloads the full light curve (star_id 103426989, default 2-pixel aperture, all bands) from
https://asassn-v3.ifa.hawaii.edu/v3/stars/103426989/lc (cached as asassn_raw.csv, not committed),
keeps points with quality == 0, and writes asassn_binned.csv (30-day medians per band, with
1.2533 * robust sigma / sqrt(n) errors) and asassn_summary.json (pre-dimming baselines and the
deepest seasonal median). Pre-dimming baseline: all points before 2020.80.

Run: uv run --no-project -q --with requests,numpy,astropy python asassn_lc.py
"""

import json
from pathlib import Path

import numpy as np
import requests
from astropy.table import Table
from astropy.time import Time

HERE = Path(__file__).resolve().parent
RAW = HERE / "asassn_raw.csv"
URL = "https://asassn-v3.ifa.hawaii.edu/v3/stars/103426989/lc"
PARAMS = dict(aperture="default", band="all", cols="lean", coverage="available", error_model="legacy",
              exclude_quality="0", fields="all", format="csv", rows="all")
T_DIM = 2020.80


def main():
    if not RAW.exists():
        r = requests.get(URL, params=PARAMS, timeout=300)
        r.raise_for_status()
        RAW.write_bytes(r.content)
    lines = [l for l in RAW.read_text().splitlines() if not l.startswith("#")]
    t = Table.read(lines, format="ascii.csv")
    yr = Time(np.asarray(t["bjd"], float), format="jd").jyear
    q = np.asarray(t["quality"], int)
    mag = np.asarray(t["mag"], float)
    band = np.asarray(t["band"]).astype(str)
    out, summ = [], {"n_points": int(len(t)), "n_quality0": int((q == 0).sum())}
    for b in ("V", "g"):
        s = (band == b) & (q == 0) & np.isfinite(mag)
        base = float(np.median(mag[s & (yr < T_DIM)]))
        summ[f"{b}_baseline"] = round(base, 3)
        summ[f"{b}_n"] = int(s.sum())
        summ[f"{b}_span"] = [round(float(yr[s].min()), 2), round(float(yr[s].max()), 2)]
        pre = s & (yr < T_DIM)
        summ[f"{b}_pre_robust_sigma"] = round(float(1.4826 * np.median(np.abs(mag[pre] - base))), 3)
        edges = np.arange(np.floor(yr[s].min() * 365.25 / 30) * 30 / 365.25, yr[s].max() + 0.1, 30 / 365.25)
        for lo, hi in zip(edges[:-1], edges[1:]):
            k = s & (yr >= lo) & (yr < hi)
            if k.sum() < 3:
                continue
            v = mag[k]
            sig = 1.4826 * np.median(np.abs(v - np.median(v)))
            out.append((b, float(np.median(yr[k])), float(np.median(v)), float(np.median(v) - base),
                        float(1.2533 * max(sig, 0.005) / np.sqrt(k.sum())), int(k.sum())))
        # seasonal (half-year) medians, for the deepest point
        seas = []
        for lo in np.arange(2016.0, 2027.0, 0.5):
            k = s & (yr >= lo) & (yr < lo + 0.5)
            if k.sum() >= 20:
                seas.append((float(lo), float(np.median(mag[k]) - base), int(k.sum())))
        if seas:
            deep = max(seas, key=lambda x: x[1])
            summ[f"{b}_deepest_halfyear"] = dict(start=deep[0], dmag=round(deep[1], 3), n=deep[2])
            summ[f"{b}_halfyear"] = [dict(start=a, dmag=round(d, 3), n=n) for a, d, n in seas]
    with open(HERE / "asassn_binned.csv", "w") as f:
        f.write("band,year,mag,dmag,dmag_err,n\n")
        for b, y, m, d, e, n in out:
            f.write(f"{b},{y:.4f},{m:.3f},{d:.3f},{e:.3f},{n}\n")
    (HERE / "asassn_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
