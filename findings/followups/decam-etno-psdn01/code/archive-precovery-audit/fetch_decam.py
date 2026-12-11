"""Download one CCD per DECam exposure listed by find_decam.py: the SIA service names the exposure's CCDs near the
prediction; the nearest three are fetched in turn (single HDU, Rice-compressed) until one holds the predicted pixel.
Saved as compressed NPZ (image + primary and CCD headers). Exposures where no CCD holds it are marked 'off_chip'.

    python fetch_decam.py EXPOSURES.json CACHE_DIR
"""
import json, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive as A

exps = json.load(open(sys.argv[1]))
cache = Path(sys.argv[2]); cache.mkdir(parents=True, exist_ok=True)
for e in exps:
    stem = e["file"].replace(".fits.fz", "")
    if (cache / f"{stem}.npz").exists() or list(cache.glob(e["file"] + ".*")):
        continue
    outcome = "off_chip"
    for sep, ext in A.decam_ccds(e["file"], e["pred_ra"], e["pred_dec"])[:3]:
        got = A.decam_hdu(e["md5"], ext)
        if got is None:
            outcome = "proprietary"
            break
        h0, h1, img = got
        x, y = A.wcs_from_dict(A.header_to_dict(h1)).all_world2pix(e["pred_ra"], e["pred_dec"], 0)
        if 0 <= x < img.shape[1] and 0 <= y < img.shape[0]:
            np.savez_compressed(cache / f"{stem}.npz", img=img.astype(np.float32),
                                h0=json.dumps(A.header_to_dict(h0)), h1=json.dumps(A.header_to_dict(h1)))
            outcome = f"ok {h1.get('EXTNAME')}"
            break
    if not outcome.startswith("ok"):
        (cache / f"{e['file']}.{outcome}").write_text("{}")
    print(e["file"], outcome, flush=True)
