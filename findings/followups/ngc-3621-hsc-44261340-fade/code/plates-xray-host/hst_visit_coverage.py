"""Which single-visit HST images contain HSC 44261340, and has HST ever taken a spectrum there?
Queries MAST for every HST observation within 3' and tests the star against each observation's footprint
(s_region polygons). Multi-visit skycell mosaics (hst_skycell-*) are left out: their t_min is the earliest
frame anywhere on the 0.2-degree tile, not at the star. Calibration frames (DARK, FLAT, EARTH-CALIB,
TUNGSTEN, etc.) are dropped. Also lists HST spectra within 3' and any Roman observation within 30'.
Writes hst_visit_coverage.json. Run: uv run --no-project -q --with astroquery,astropy python hst_visit_coverage.py"""
import json, re
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from astroquery.mast import Observations
HERE = Path(__file__).resolve().parent
RA, DEC = 169.553735, -32.828286
T = SkyCoord(RA, DEC, unit="deg")
CAL = ("DARK", "FLAT", "EARTH", "TUNGSTEN", "BIAS", "DEUTERIUM", "KSPOTS", "INTFLAT", "NONE", "ANY-CAL")


def inside(sreg):
    hit = False
    for m in re.finditer(r"POLYGON\s+(?:ICRS\s+|J2000\s+)?([-\d.\s]+)", str(sreg), re.I):
        v = np.array(m.group(1).split(), float)
        v = v[: len(v) // 2 * 2].reshape(-1, 2)
        x = (v[:, 0] - RA) * np.cos(np.radians(DEC)); y = v[:, 1] - DEC
        c = False
        for i in range(len(v)):
            j = i - 1
            if (y[i] > 0) != (y[j] > 0) and 0 < (x[j] - x[i]) * (0 - y[i]) / (y[j] - y[i]) + x[i]:
                c = not c
        hit |= c
    return hit


obs = Observations.query_criteria(coordinates=T, radius=3 * u.arcmin, obs_collection="HST")
imgs, specs = [], []
for r in obs:
    tgt = str(r["target_name"]).upper()
    oid = str(r["obs_id"])
    if str(r["dataproduct_type"]) == "spectrum":
        specs.append(dict(obs_id=oid, instrument=str(r["instrument_name"]), filters=str(r["filters"]),
                          date=Time(r["t_min"], format="mjd").iso[:10], target=tgt, proposal=str(r["proposal_id"]),
                          sep_arcsec=round(SkyCoord(r["s_ra"], r["s_dec"], unit="deg").separation(T).arcsec, 1)))
        continue
    if oid.startswith("hst_skycell") or str(r["filters"]) == "detection" or any(k in tgt for k in CAL):
        continue
    if inside(r["s_region"]):
        imgs.append(dict(obs_id=oid, instrument=str(r["instrument_name"]), filters=str(r["filters"]),
                         date=Time(r["t_min"], format="mjd").iso[:10], exptime=float(r["t_exptime"]),
                         proposal=str(r["proposal_id"]), target=tgt))
imgs.sort(key=lambda d: d["date"])
seen = set()
print("Single-visit science images containing the star:")
for d in imgs:
    k = (d["date"], d["instrument"], d["filters"], d["proposal"])
    if k in seen:
        continue
    seen.add(k)
    print(" ", d["date"], d["instrument"], d["filters"], d["exptime"], d["proposal"], d["target"])
print("HST spectra within 3':", len(specs), sorted({(s["target"], s["sep_arcsec"]) for s in specs}))
# the 2019 PHANGS-HST ACS parallels
ph = [dict(obs_id=str(r["obs_id"]), filters=str(r["filters"]), contains_star=bool(inside(r["s_region"])),
           centre_sep_arcmin=round(SkyCoord(r["s_ra"], r["s_dec"], unit="deg").separation(T).arcmin, 2))
      for r in Observations.query_criteria(proposal_id="15654", instrument_name="ACS/WFC")
      if str(r["obs_id"]).startswith(("jdxr20", "jdxr21"))]
print("2019 PHANGS-HST ACS visits on NGC 3621:", ph)
roman = len(Observations.query_criteria(coordinates=T, radius=30 * u.arcmin, obs_collection="ROMAN"))
print("Roman observations within 30':", roman)
(HERE / "hst_visit_coverage.json").write_text(json.dumps(dict(images=imgs, spectra=specs, phangs_acs_2019=ph,
                                                              roman_within_30arcmin=roman), indent=1))
