"""Download the inputs of the plate check for Gaia DR4 2010421002384153472.

- 12 arcmin DSS cutouts of every survey that covers the star (POSS-I O and E, Quick V, POSS-II J, F and N, and
  the two GSC phase-2 products) from https://archive.stsci.edu/cgi-bin/dss_search, into dss/.
  The DSS images are licensed CC BY-NC-SA 4.0 and are not committed (dss/ is git-ignored).
- The Pan-STARRS1 DR2 mean catalogue within 7 arcmin (MAST catalogs API), into dss/ps1_mean.csv.

Run from this folder:
    uv run --no-project -q --with numpy,astropy,astroquery,requests python fetch.py
"""
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
DSS = HERE / "dss"
RA, DEC = 348.636351, 58.532903
SIZE_ARCMIN = 12
SURVEYS = ["poss1_blue", "poss1_red", "quickv", "poss2ukstu_blue", "poss2ukstu_red", "poss2ukstu_ir",
           "phase2_gsc1", "phase2_gsc2"]


def get_dss(name):
    out = DSS / f"{name}.fits"
    if out.exists():
        return
    for k in range(4):
        try:
            r = requests.get("https://archive.stsci.edu/cgi-bin/dss_search", timeout=300, params=dict(
                v=name, r=f"{RA}", d=f"{DEC}", e="J2000", h=SIZE_ARCMIN, w=SIZE_ARCMIN, f="fits"))
            r.raise_for_status()
            if r.content[:6] != b"SIMPLE":
                print(f"{name}: no FITS returned")
                return
            out.write_bytes(r.content)
            print(f"{name}: {len(r.content)} bytes")
            return
        except requests.RequestException as err:
            print(f"{name}: {err}, retry {k + 1}")
            time.sleep(5 * (k + 1))


def get_gaia():
    """Gaia DR4 sources with G < 20 within 5 arcmin, for the quiescent PS1-band reference of the target."""
    out = DSS / "gaia_field.csv"
    if out.exists():
        return
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    t = Gaia.launch_job(f"""SELECT source_id, ra, dec, phot_g_mean_mag AS gmag, phot_variable_flag
        FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({RA},{DEC},{5 / 60}))
        AND phot_g_mean_mag < 20""").get_results()
    t.write(out, format="csv", overwrite=True)
    print(f"Gaia: {len(t)} rows")


def get_ps1():
    out = DSS / "ps1_mean.csv"
    if out.exists():
        return
    p = dict(ra=RA, dec=DEC, radius=7 / 60, nDetections_gt=1, pagesize=100000,
             columns="[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,"
                     "iMeanKronMag,gMeanPSFMagErr,rMeanPSFMagErr,iMeanPSFMagErr]")
    for k in range(4):
        try:
            r = requests.get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv", params=p, timeout=90)
            r.raise_for_status()
            out.write_bytes(r.content)
            print(f"PS1: {r.content.count(b'\n') - 1} rows")
            return
        except requests.RequestException as err:
            print(f"PS1: {err}, retry {k + 1}")
            time.sleep(10 * (k + 1))


if __name__ == "__main__":
    DSS.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(get_dss, SURVEYS))
    get_ps1()
    get_gaia()
