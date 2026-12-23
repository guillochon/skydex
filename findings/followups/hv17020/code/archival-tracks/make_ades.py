"""Draft ADES PSV (version 2017) of the accepted new positions. Nothing is sent anywhere.   python make_ades.py newfit.json out.psv"""
import json, sys
R = json.load(open(sys.argv[1]))["new"]
INFO = {"T14": ("CFHT 3.6 m, MegaCam", "3.6"), "T09": ("Subaru 8.2 m, Hyper Suprime-Cam (HSC-SSP PDR3)", "8.2")}
L = ["# version=2017"]
for stn in ("T14", "T09"):
    tel, ap = INFO[stn]
    L += ["# observatory", f"! mpcCode {stn}", "# submitter", "! name J. Guillochon", "# observers", "! name Archival data (complete before use)", "# measurers", "! name J. Guillochon", "# telescope", "! design Reflector", f"! aperture {ap}", "! detector CCD",
          "# comment", f"! line DRAFT, NOT SUBMITTED. Archival images: {tel}. Positions tied to Gaia DR3 field stars.",
          "! line Matched-filter peak within 0.8 arcsec of the published-orbit prediction. notes K: several exposures aligned on the predicted motion.",
          "! line The 2017-06-27 and 2017-08-27 positions lie 0.20 and 0.27 arcsec from the prediction (see the follow-up text).",
          "trkSub|mode|stn|obsTime|ra|dec|rmsRA|rmsDec|astCat|mag|rmsMag|band|photCat|notes|remarks"]
    for r in R:
        if r["stn"] != stn: continue
        L.append("|".join(["HV17020", "CCD", stn, r["utc"], f"{r['ra']:.7f}", f"{r['dec']:+.7f}", f"{r['sig_as']:.3f}", f"{r['sig_as']:.3f}", "Gaia3", *(["", "", "", ""] if "gri" in r["name"] else [f"{r['mag']:.2f}", f"{r['mag_err']:.2f}", "P" + r["band"], "PS1_DR1"]), "K" if len(r["frames"]) > 1 else "", f"S/N {r['snr']:.1f}; exposures " + " ".join(r["frames"])]))
open(sys.argv[2], "w", newline="\n").write("\n".join(L) + "\n"); print("\n".join(L))
