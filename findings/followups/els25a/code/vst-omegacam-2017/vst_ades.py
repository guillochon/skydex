"""ADES PSV (version 2022) for the ESO VST / OmegaCAM (MPC 309) positions of ELS25A. DRAFT ONLY: NOT SUBMITTED.

One record per night: the 2-D Gaussian fit to the object-frame shift-and-stack of that night's exposures
(vst_phot.py 'astrometry'), at the mean mid-exposure time (UTC). Single exposures reach only S/N 2-5, so the
stacked position is the measurement. rmsRA = rmsDec = sqrt((1.5 x fit error)^2 + mean Gaia DR3 astrometric rms of
the exposures^2), floored at 0.08" (x1.5: resampled residual stamps have correlated pixel noise). The combined
forced magnitude goes in a comment line (its calibration is the Legacy Surveys DR10, which has no ADES photCat code).

python vst_ades.py OUT.psv PREFIX:band ...
"""
import json, math, sys
from astropy.time import Time

HDR = """# version=2022
# observatory
! mpcCode 309
! name Cerro Paranal (ESO VLT Survey Telescope, OmegaCAM)
# submitter
! name J. Guillochon
# observers
! name KiDS collaboration (public ESO archive data)
# measurers
! name J. Guillochon
# telescope
! name ESO VLT Survey Telescope
! design Reflector
! aperture 2.6
! detector CCD
# comment
! line DRAFT, NOT SUBMITTED. Archival precovery of ELS25A (skydex.org/els25a) in public raw
! line KiDS OmegaCAM exposures: overscan-subtracted CCDs, local affine astrometry on Gaia DR3
! line (proper motions to the epoch), static sky modelled from Legacy Surveys DR10 and
! line subtracted, exposures shift-and-stacked along the predicted motion; one position per night.
"""
FIELDS = ["permID", "provID", "trkSub", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "notes"]


def main(out, sets):
    rows, notes = [], []
    for s in sets:
        prefix, band = s.split(":")
        o = json.load(open(prefix + ".json"))
        a, c = o["astrometry"], o["combined"]["fixed"]
        sig = max(math.hypot(1.5 * max(a["err_E_fit"], a["err_N_fit"]), a["ast_rms_mean"]), 0.08)
        t = Time(a["mjd_utc"], format="mjd", scale="utc").isot
        rows.append(dict(permID="", provID="", trkSub="ELS25A", mode="CCD", stn="309", obsTime=t[:23] + "Z",
                         ra=f"{a['ra']:.7f}", dec=f"{a['dec']:+.7f}", rmsRA=f"{sig:.3f}", rmsDec=f"{sig:.3f}", astCat="Gaia3", notes=""))
        notes.append(f"{t[:10]}: {len(o['exposures'])} x {band} exposures stacked; forced {band} = {c['mag']:.2f} +- {c['mag_err']:.2f} AB, S/N {c['snr']:.1f}")
    w = {f: max(len(f), *(len(r[f]) for r in rows)) for f in FIELDS}
    lines = ["|".join(f.ljust(w[f]) for f in FIELDS)] + ["|".join(r[f].rjust(w[f]) for f in FIELDS) for r in rows]
    hdr = HDR + "".join(f"! line {n}\n" for n in notes)
    open(out, "w", encoding="utf-8").write(hdr + "\n" + "\n".join(lines) + "\n")
    print(hdr + "\n" + "\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
