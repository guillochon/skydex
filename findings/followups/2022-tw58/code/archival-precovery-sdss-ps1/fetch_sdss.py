"""SDSS DR17 corrected frames that SSOIS lists for 2022 TW58 (runs 7243 and 7265, camcol 3). Run 7220 (2007-12-06)
is also listed, but the predicted place falls in the gap between camcols 2 and 3, so it is not fetched. -> sdss/"""
import os
import requests

os.makedirs("sdss", exist_ok=True)
for run, fields in ((7243, (129, 130)), (7265, (126, 127))):
    for fld in fields:
        for b in "ugriz":
            name = f"frame-{b}-{run:06d}-3-{fld:04d}.fits.bz2"
            if os.path.exists(f"sdss/{name}"):
                continue
            r = requests.get(f"https://data.sdss.org/sas/dr17/eboss/photoObj/frames/301/{run}/3/{name}", timeout=300)
            r.raise_for_status()
            open(f"sdss/{name}", "wb").write(r.content)
            print(name)
