"""Modern light curves of Gaia DR4 4404112795931977984: ASAS-SN Sky Patrol V3 (2012-2026) and ZTF DR (2018-).

ASAS-SN: star_id 86013530 (AV3_154752.58-012956.9, 0.08 arcsec from the Gaia position, from the
v3 cone search), default aperture, all bands, quality == 0. ZTF: IRSA light-curve service, 1.5 arcsec
cone, catflags == 0 and airmass < 2.0 (one night at airmass 2.4-2.6 reads
0.3 mag faint in r), with each field/CCD object offset to a common median. The raw downloads are cached as asassn_raw.csv and ztf_raw.csv (not committed).

For each band: median, robust sigma (1.4826 MAD), the fraction of single points more than 0.3 and
0.5 mag fainter than the median, and the faintest 30-day median (>= 3 points). Writes
modern_binned.csv (30-day medians, dmag relative to the band median, error 1.2533 sigma / sqrt(n))
and modern_summary.json.

Run: uv run --no-project -q --with requests,numpy,astropy python modern_lc.py
"""

import json
from pathlib import Path

import numpy as np
import requests
from astropy.table import Table
from astropy.time import Time

HERE = Path(__file__).resolve().parent
RA, DEC = 236.9690791, -1.4991597
ASN_URL = "https://asassn-v3.ifa.hawaii.edu/v3/stars/86013530/lc"
ASN_PARAMS = dict(aperture="default", band="all", cols="lean", coverage="available", error_model="legacy",
                  exclude_quality="0", fields="all", format="csv", rows="all")
ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def get(fn, url, params):
    if not fn.exists():
        for attempt in range(4):
            try:
                r = requests.get(url, params=params, timeout=600)
                r.raise_for_status()
                fn.write_bytes(r.content)
                break
            except requests.RequestException as err:
                print(url, err, "retry", attempt + 1)
    return fn.read_text()


def summarise(name, yr, mag, out, summ):
    med = float(np.median(mag))
    dev = mag - med
    sig = float(1.4826 * np.median(np.abs(dev)))
    s = dict(n=int(mag.size), span=[round(float(yr.min()), 2), round(float(yr.max()), 2)],
             median=round(med, 3), robust_sigma=round(sig, 3),
             frac_fainter_0p3=round(float(np.mean(dev > 0.3)), 4),
             frac_fainter_0p5=round(float(np.mean(dev > 0.5)), 4),
             n_fainter_0p5=int(np.sum(dev > 0.5)), faintest_point=round(float(dev.max()), 3))
    step = 30 / 365.25
    edges = np.arange(yr.min(), yr.max() + step, step)
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (yr >= lo) & (yr < hi)
        if k.sum() < 3:
            continue
        v = dev[k]
        e = 1.2533 * max(1.4826 * np.median(np.abs(v - np.median(v))), 0.005) / np.sqrt(k.sum())
        bins.append((float(np.median(yr[k])), float(np.median(v)), float(e), int(k.sum())))
        out.append((name, *bins[-1]))
    deep = max(bins, key=lambda b: b[1])
    s["faintest_30d_median"] = dict(year=round(deep[0], 3), dmag=round(deep[1], 3), err=round(deep[2], 3), n=deep[3])
    s["n_30d_bins"] = len(bins)
    summ[name] = s


def main():
    out, summ = [], {}
    lines = [l for l in get(HERE / "asassn_raw.csv", ASN_URL, ASN_PARAMS).splitlines() if not l.startswith("#")]
    t = Table.read(lines, format="ascii.csv")
    yr = Time(np.asarray(t["bjd"], float), format="jd").jyear
    q = np.asarray(t["quality"], int)
    mag = np.asarray(t["mag"], float)
    band = np.asarray(t["band"]).astype(str)
    for b in ("V", "g"):
        s = (band == b) & (q == 0) & np.isfinite(mag)
        summarise(f"ASAS-SN {b}", yr[s], mag[s], out, summ)
    txt = get(HERE / "ztf_raw.csv", ZTF_URL, {"POS": f"CIRCLE {RA} {DEC} 0.000417", "BANDNAME": "g,r",
                                                "FORMAT": "csv"})
    z = Table.read(txt.splitlines(), format="ascii.csv")
    zyr = Time(np.asarray(z["mjd"], float), format="mjd").jyear
    zf = np.asarray(z["filtercode"]).astype(str)
    zc = np.asarray(z["catflags"], int)
    zm = np.asarray(z["mag"], float)
    za = np.asarray(z["airmass"], float)
    zo = np.asarray(z["oid"], np.int64)
    summ["ztf_oids"] = sorted({int(o) for o in zo})
    summ["ztf_cuts"] = "catflags == 0, airmass < 2.0; each ZTF field/CCD object (oid) shifted to the band's main-oid median"
    for b in ("zg", "zr"):
        s = (zf == b) & (zc == 0) & np.isfinite(zm) & (za < 2.0)
        summ[f"ZTF {b[1]} rejected_airmass_ge_2"] = int(np.sum((zf == b) & (zc == 0) & (za >= 2.0)))
        m = zm.copy()
        main = max({o for o in zo[s]}, key=lambda o: np.sum(zo[s] == o))
        for o in set(zo[s]):
            k = s & (zo == o)
            m[k] += np.median(zm[s & (zo == main)]) - np.median(zm[k])
        summarise(f"ZTF {b[1]}", zyr[s], m[s], out, summ)
    with open(HERE / "modern_binned.csv", "w") as f:
        f.write("survey_band,year,dmag,dmag_err,n\n")
        for name, y, d, e, n in out:
            f.write(f"{name},{y:.4f},{d:.3f},{e:.3f},{n}\n")
    (HERE / "modern_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
