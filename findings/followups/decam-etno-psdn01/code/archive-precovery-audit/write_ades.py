"""Draft ADES PSV (p9watch.ades.archive_psv; nothing is sent) for the new DECam position(s) of PSDN01 measured by
measure_decam.py: exposures not in the skydex ADES file, forced S/N >= 3, a centroid, no Gaia/PS1 source within 6",
and decoy false-match fraction < 2 %.

    python write_ades.py MEAS.json OUT.psv
"""
import os, json, sys
from pathlib import Path

sys.path.insert(0, os.environ.get("P9WATCH_PATH", "p9watch-src"))  # p9watch package (J. Guillochon; not public)
from p9watch import ades

ades.ARCHIVE["W84"] = dict(name="Cerro Tololo-DECam", observers="NOIRLab DECam archive",
                           telescope=[("design", "Reflector"), ("aperture", "4.0"), ("detector", "CCD"),
                                      ("name", "Blanco 4-m - DECam")],
                           astCat="Gaia3", software="2-D Gaussian centroid + local Gaia DR3 fit (CP WCS corrected)")
rows = []
for r in json.load(open(sys.argv[1])):
    if r.get("status") != "measured" or r.get("known") or r.get("ra") is None:
        continue
    near = min(x for x in (r.get("nearest_gaia_arcsec"), r.get("nearest_ps1_arcsec"), 99) if x is not None)
    if r["snr_forced"] < 3 or near < 6 or r["decoy_frac_above"] >= 0.02:
        continue
    rows.append(dict(trkSub="PSDN01", mode="CCD", stn="W84", obsTime=ades.iso_utc(r["mjd_mid"]),
                     ra=f"{r['ra']:.7f}", dec=f"{r['dec']:.7f}", rmsRA=f"{r['err_ra']:.3f}", rmsDec=f"{r['err_dec']:.3f}",
                     astCat="Gaia3", mag=f"{r['mag_forced']:.2f}", rmsMag=f"{r['mag_err']:.2f}", band=r["band"],
                     remarks=f"DECam EXPNUM {r['expnum']} CCD {r['ccd']} PROPID {r['propid']}; S/N {r['snr_forced']:.1f}"))
txt = ades.archive_psv(rows, "Independent researcher")
txt = txt.replace("! photometry 2-D Gaussian centroid + local Gaia DR3 fit (CP WCS corrected)", "! photometry Forced Gaussian-PSF flux, PS1 DR2 zero point")
txt = txt.replace("|band|", "|band|").replace("! line Archival precovery: catalog positions as published, linked by p9watch",
                  "! line Archival DECam position measured on the InstCal CCD at the orbit prediction")
Path(sys.argv[2]).write_text(txt)
print(txt)
