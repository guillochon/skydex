"""Decoy test on the HSC CCDs, as decoys.py for DECam: the same forced measurement (measure_hsc, same prediction
covariance) at 16 positions per CCD offset 12" and 24" from the prediction in 8 directions. A hit is S/N_fit >= 5 within
1" of the decoy position, point-like (0.6 < s_ratio < 1.6).

    python decoys_hsc.py fit.json hsc_meas.json HSC_DIR out.json
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import measure_hsc as H

M, IM = H.M, H.IM
H.install()
pf = M.pred_fn_factory(json.load(open(sys.argv[1])), stn="T09")
res = []
for r in json.load(open(sys.argv[2])):
    if r.get("status") != "measured":
        continue
    path = Path(sys.argv[3]) / r["path"]
    a_true, d_true, _ = pf(r["mid"])
    IM.gaia_stars = lambda ra, dec, radius=0.07, gmax=20.5, a_true=a_true, d_true=d_true: M.gaia_stars_qm(a_true, d_true)
    for rad in (12.0, 24.0):
        for k in range(8):
            th = 2 * math.pi * k / 8
            dx, dy = rad * math.sin(th), rad * math.cos(th)

            def fn(mid, dx=dx, dy=dy):
                a0, d0, C = pf(mid)
                return a0 + dx / 3600 / math.cos(math.radians(d0)), d0 + dy / 3600, C
            try:
                m, _ = IM.measure(path, fn)
            except Exception as e:  # noqa: BLE001
                res.append(dict(file=r["file"], rad=rad, k=k, err=str(e)[:100]))
                continue
            off = m.get("offset") or [99, 99]
            hit = bool((m.get("snr_fit") or 0) >= 5 and math.hypot(*off) < 1.0 and 0.6 < (m.get("s_ratio") or 0) < 1.6)
            res.append(dict(file=r["file"], rad=rad, k=k, snr=m.get("snr_fit"), off=math.hypot(*off), hit=hit, err=m.get("err")))
    n = [x for x in res if x["file"] == r["file"] and x.get("snr") is not None]
    print(r["file"], len(n), sum(x["hit"] for x in n), flush=True)
ok = [x for x in res if x.get("snr") is not None]
summary = dict(n_decoys=len(ok), hits=int(sum(x["hit"] for x in ok)), rate=float(np.mean([x["hit"] for x in ok])) if ok else None)
print(summary)
json.dump(dict(summary=summary, decoys=res), open(sys.argv[4], "w"), indent=1, default=float)
