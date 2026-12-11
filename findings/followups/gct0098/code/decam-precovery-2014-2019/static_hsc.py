"""Static check across the HSC CCDs: forced PSF S/N at each measured (raw WCS) position on every other HSC CCD that
covers it and was taken when the mover was elsewhere (predicted displacement > 3 PSF FWHM). A star or galaxy at the
position would show there; a mover leaves nothing.

    python static_hsc.py fit.json hsc_meas.json HSC_DIR out.json
"""
import json
import math
import sys
from pathlib import Path

import measure_hsc as H

M, IM = H.M, H.IM
H.install()
pf = M.pred_fn_factory(json.load(open(sys.argv[1])), stn="T09")
meas = [r for r in json.load(open(sys.argv[2])) if r.get("status") == "measured"]
ccds = {r["file"]: H.open_hsc(Path(sys.argv[3]) / r["path"]) for r in json.load(open(sys.argv[2]))}
out = []
for r in meas:
    for f, (h0, h1, d, w, mid) in ccds.items():
        if f == r["file"]:
            continue
        a, de, _ = pf(mid)
        disp = math.hypot((a - r["ra"]) * math.cos(math.radians(de)), de - r["dec"]) * 3600
        x, y = w.world2pix(r["ra_raw"], r["dec_raw"])
        if x[0] < -1e5:
            continue
        st, o = IM.stamp(d, x[0], y[0])
        if st is None or not (st == st).all():
            continue
        if disp < 3 * r["fwhm"]:
            out.append(dict(file=r["file"], other=f, dt_d=mid - r["mid"], mover_displacement=disp, snr=None,
                            note="mover too close"))
            continue
        bg, sg = IM.background(st)
        fl, e = IM.psf_flux(st - bg, float(x[0] - o[0]), float(y[0] - o[1]), r["fwhm"] / 2.355 / H.HSC_PIX, sg)
        out.append(dict(file=r["file"], other=f, dt_d=mid - r["mid"], mover_displacement=disp, snr=fl / e))
        print(r["file"], f, f"dt {mid - r['mid']:+.3f} d", f"mover {disp:.1f}\"", f"S/N {fl / e:.1f}", flush=True)
json.dump(out, open(sys.argv[4], "w"), indent=1, default=float)
