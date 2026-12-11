"""Download 20 arcmin Digitized Sky Survey cutouts around Gaia DR4 6847340813826419200, and the PS1 field.

Writes one FITS file per DSS survey name into the directory given as the first argument (not committed:
the DSS images are licensed CC BY-NC-SA 4.0), plus ps1_mean.csv, the Pan-STARRS1 DR2 mean catalogue within
0.17 deg. Prints each plate's survey, plate id, date and emulsion.

    uv run --no-project -q --with astropy,requests python fetch_dss.py <dss_dir>
"""

import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

RA, DEC = 304.728528, -26.146431
SIZE = 20  # arcmin
SURVEYS = ["poss1_blue", "poss1_red", "quickv", "poss2ukstu_blue", "poss2ukstu_red", "poss2ukstu_ir",
           "phase2_gsc1", "phase2_gsc2"]


def get(name, out):
    path = out / f"{name}.fits"
    if path.exists():
        return
    for attempt in range(4):
        try:
            r = requests.get("https://archive.stsci.edu/cgi-bin/dss_search", timeout=300, params=dict(
                v=name, r=f"{RA}", d=f"{DEC}", e="J2000", h=SIZE, w=SIZE, f="fits"))
            r.raise_for_status()
            if r.content[:6] != b"SIMPLE":
                print(f"{name}: no FITS returned")
                return
            path.write_bytes(r.content)
            return
        except requests.RequestException as err:
            print(f"{name}: {err}, retry {attempt + 1}")
            time.sleep(5)


def ps1(out):
    path = out / "ps1_mean.csv"
    if path.exists():
        return
    p = dict(ra=RA, dec=DEC, radius=0.17, nDetections_gt=4, pagesize=50000,
             columns="objID,raMean,decMean,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,iMeanKronMag")
    for attempt in range(4):
        try:
            r = requests.get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv", params=p, timeout=90)
            r.raise_for_status()
            path.write_bytes(r.content)
            return
        except requests.RequestException as err:
            print(f"PS1: {err}, retry {attempt + 1}")


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda n: get(n, out), SURVEYS))
    ps1(out)
    for name in SURVEYS:
        f = out / f"{name}.fits"
        if f.exists():
            h = fits.getheader(f)
            print(f"{name:16s} {h.get('SURVEY', ''):10s} plate {str(h.get('PLATEID', '')):6s} {h.get('DATE-OBS', '')} "
                  f"emulsion {h.get('EMULSION', '')} filter {h.get('FILTER', '')} exp {h.get('EXPOSURE', '')} min "
                  f"pix {h.get('XPIXELSZ', '')} um")


if __name__ == "__main__":
    main()
