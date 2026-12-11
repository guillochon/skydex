"""Download public raw OmegaCAM exposures (ESO archive, anonymous) by dp_id.  python vst_fetch.py DIR DP_ID ..."""
import sys, time, requests
from pathlib import Path
D = Path(sys.argv[1]); D.mkdir(exist_ok=True)
for dp in sys.argv[2:]:
    f = D / (dp.replace(":", "-") + ".fits.fz")
    if f.exists() and f.stat().st_size > 2e8:
        continue
    t0 = time.time()
    with requests.get(f"https://dataportal.eso.org/dataPortal/file/{dp}", stream=True, timeout=1800) as r:
        r.raise_for_status()
        with open(f, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    print(dp, f.stat().st_size, f"{time.time() - t0:.0f} s", flush=True)
