"""Draft ADES PSV (version 2022) for the new DECam position(s) of PSDN01 measured by measure_decam.py. Nothing is sent.
Rows: exposures not in the skydex ADES file, forced S/N >= 3, a centroid, no Gaia/PS1 source within 6", and a decoy
false-match fraction < 2 %.

    python write_ades.py MEAS.json OUT.psv
"""
import json, sys
from pathlib import Path

HEADER = [
    ("observatory", [("mpcCode", "W84"), ("name", "Cerro Tololo-DECam")]),
    ("submitter", [("name", "J. Guillochon"), ("institution", "Independent researcher")]),
    ("observers", [("name", "NOIRLab DECam archive")]),
    ("measurers", [("name", "J. Guillochon")]),
    ("telescope", [("design", "Reflector"), ("aperture", "4.0"), ("detector", "CCD"), ("name", "Blanco 4-m - DECam")]),
    ("software", [("astrometry", "2-D Gaussian centroid + local Gaia DR3 fit (CP WCS corrected)"),
                  ("photometry", "Forced Gaussian-PSF flux, PS1 DR2 zero point")]),
]
FIELDS = ["trkSub", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "mag", "rmsMag", "band", "remarks"]


def iso(mjd):
    from astropy.time import Time
    return Time(mjd, format="mjd", scale="utc").isot[:23] + "Z"


rows = []
for r in json.load(open(sys.argv[1])):
    if r.get("status") != "measured" or r.get("known") or r.get("ra") is None:
        continue
    near = min(x for x in (r.get("nearest_gaia_arcsec"), r.get("nearest_ps1_arcsec"), 99) if x is not None)
    if r["snr_forced"] < 3 or near < 6 or r["decoy_frac_above"] >= 0.02:
        continue
    rows.append(dict(trkSub="PSDN01", mode="CCD", stn="W84", obsTime=iso(r["mjd_mid"]), ra=f"{r['ra']:.7f}",
                     dec=f"{r['dec']:.7f}", rmsRA=f"{r['err_ra']:.3f}", rmsDec=f"{r['err_dec']:.3f}", astCat="Gaia3",
                     mag=f"{r['mag_forced']:.2f}", rmsMag=f"{r['mag_err']:.2f}", band=r["band"],
                     remarks=f"DECam EXPNUM {r['expnum']} CCD {r['ccd']} PROPID {r['propid']}; S/N {r['snr_forced']:.1f}"))
lines = ["# version=2022"]
for block, items in HEADER:
    lines += [f"# {block}"] + [f"! {k} {v}" for k, v in items]
lines += ["# fundingSource none (independent research)", "# comment",
          "! line Archival DECam position measured on the InstCal CCD at the orbit prediction"]
width = {f: max([len(f)] + [len(r[f]) for r in rows]) for f in FIELDS}
lines.append("|".join(f.ljust(width[f]) for f in FIELDS))
lines += ["|".join(r[f].rjust(width[f]) for f in FIELDS) for r in rows]
txt = "\n".join(lines) + "\n"
Path(sys.argv[2]).write_text(txt)
print(txt)
