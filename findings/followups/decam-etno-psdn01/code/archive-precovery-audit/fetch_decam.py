"""Download one CCD per public DECam exposure that holds PSDN01's predicted position (p9watch.decam._acquire:
LS template probe, SIA CCD lookup, NOIRLab retrieve of that HDU only). Cached as compressed NPZ (image + headers).

    python fetch_decam.py TRACK.npz EXPOSURES.json CACHE_DIR
"""
import json, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackeph as T

trk = T.Track(sys.argv[1])
T.patch_p9watch(trk.pv.shape[1])
from p9watch import decam

exps = json.load(open(sys.argv[2]))
cache = Path(sys.argv[3]); cache.mkdir(parents=True, exist_ok=True)
decam.template_available = lambda ra, dec, band: "ls-dr10"   # fetch even without a template; checked later
todo = [e for e in exps if not (cache / (e["file"].replace(".fits.fz", "") + ".npz")).exists()]
print(f"{len(todo)} to fetch")
for r, (outcome, got, n) in decam._acquired(todo):
    f = cache / (r["file"].replace(".fits.fz", "") + ".npz")
    if got is None:
        print(r["file"], outcome, n, flush=True)
        (cache / (r["file"] + f".{outcome}")).write_text(json.dumps(n))
        continue
    h0, h1, img = got
    np.savez_compressed(f, img=img.astype(np.float32), h0=json.dumps({k: str(v) for k, v in h0.items()}),
                        h1=json.dumps({k: str(v) for k, v in h1.items()}))
    print(r["file"], outcome, h1.get("EXTNAME"), img.shape, flush=True)
