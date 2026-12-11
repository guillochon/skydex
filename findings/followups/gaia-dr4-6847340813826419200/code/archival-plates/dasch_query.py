"""DASCH (Harvard plates) light curve of Gaia DR4 6847340813826419200 and of nearby comparison stars.

Selects the target by coordinates, takes the nearest APASS refcat entry, downloads the DASCH
light curves of the target and of the comparison stars within 0.6 mag of it and 15 arcmin, and counts the
plates on which the position was covered (detections plus upper limits) and how many of those reach the
target's normal brightness (limiting_mag_local fainter than the target's DASCH reference magnitude + 0.3).

Writes dasch_summary.json and dasch_target_lc.csv into the output directory (second argument);
daschlab's cache goes into the first.

    uv run --no-project -q --with daschlab,numpy python dasch_query.py <session_dir> <out_dir>
"""

import json
import sys
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord

import daschlab

RA, DEC = 304.728528, -26.146431


def arr(col):
    try:
        return np.asarray(col.filled(np.nan), float)
    except AttributeError:
        return np.asarray(col, float)


def summarise(lc, ref_mag):
    t = lc
    mag = arr(t["magcal_magdep"])
    lim = arr(t["limiting_mag_local"])
    det = np.isfinite(mag)
    out = dict(n_rows=len(t), n_detections=int(det.sum()), n_upper_limits=int((~det & np.isfinite(lim)).sum()))
    if np.isfinite(lim).any():
        out["limiting_mag_local_percentiles_10_50_90_99"] = [round(float(v), 2) for v in
                                                              np.nanpercentile(lim, [10, 50, 90, 99])]
        for thr in (ref_mag, ref_mag + 0.3, ref_mag + 1.0, ref_mag + 3.4):
            out[f"n_plates_limit_fainter_than_{thr:.2f}"] = int((lim > thr).sum())
    if det.any():
        out["detected_mag_median"] = round(float(np.nanmedian(mag[det])), 3)
    return out


def main():
    sess = daschlab.open_session(sys.argv[1])
    outdir = Path(sys.argv[2])
    sess.select_target(coords=SkyCoord(RA, DEC, unit="deg"))
    result = {}
    for refcat in ("apass",):  # a daschlab session holds one refcat
        sess.select_refcat(refcat)
        rc = sess.refcat()
        c = SkyCoord(rc["pos"]) if "pos" in rc.colnames else SkyCoord(rc["ra"], rc["dec"], unit="deg")
        sep = c.separation(SkyCoord(RA, DEC, unit="deg")).arcsec
        i0 = int(np.argmin(sep))
        ref = float(arr(rc["stdmag"])[i0])
        cols = [k for k in rc.colnames]
        print(refcat, "refcat columns:", cols)
        print(f"{refcat}: nearest entry {i0} at {sep[i0]:.2f}\", stdmag {ref:.2f}, colour "
              f"{float(arr(rc['color'])[i0]) if 'color' in cols else float('nan'):.2f}")
        lc = sess.lightcurve(i0)
        s = summarise(lc, ref)
        s.update(refcat_index=i0, refcat_sep_arcsec=round(float(sep[i0]), 2), refcat_stdmag=round(ref, 3))
        print(refcat, json.dumps(s))
        if refcat == "apass":
            lc.write(str(outdir / "dasch_target_lc.csv"), format="ascii.csv", overwrite=True)
        # comparison stars of similar magnitude
        stdmag = arr(rc["stdmag"])
        cand = np.where((np.abs(stdmag - ref) < 0.6) & (sep > 20) & (sep < 900))[0][:6]
        comps = []
        for k in cand:
            try:
                ck = summarise(sess.lightcurve(int(k)), ref)
            except Exception as err:  # noqa: BLE001
                ck = dict(error=repr(err))
            ck.update(refcat_index=int(k), sep_arcsec=round(float(sep[k]), 1), stdmag=round(float(stdmag[k]), 3))
            comps.append(ck)
            print("  comp", json.dumps(ck))
        s["comparison_stars"] = comps
        result[refcat] = s
    (outdir / "dasch_summary.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
