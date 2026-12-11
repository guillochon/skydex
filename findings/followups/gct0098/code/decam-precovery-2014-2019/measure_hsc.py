"""Forced measurements of GCT0098 on Subaru HSC-SSP PDR3 CORR images (calibrated single CCDs), measured like the DECam
CCDs (measure_decam.py): orbitsift.images.measure (OrbitSift v0.1.0) with HSC's pixel scale, WCS and timing.

    python measure_hsc.py fit.json HSC_DIR out.json

HSC_DIR holds CORR-<visit>-<ccd>.fits files (HSC-SSP PDR3 Wide, Aihara et al. 2022), one CCD per visit, the CCD
that contains the prediction. They are not redistributed here; the PDR3 archive serves them to registered users at
pdr3_wide/<tract>/<filter>/corr/.

- WCS: the image extension's TAN-SIP WCS from the pipeline (astropy, SIP applied). Its zero point is checked against
  Gaia DR3 by the same median offset of G 17-20.3 stars within 0.07 deg as for DECam (the measure's ``stars``); the
  per-star scatter about that offset is recorded as ``star_scatter``.
- Pixels flagged BAD, SAT, NO_DATA or SUSPECT in the mask extension are set to NaN, so stars or stamps touching them
  are skipped. The stamp's interpolated (INTRP, CR) pixels within 2 px of the fit are counted as ``n_intrp``.
- Mid-exposure UTC = the mean of the UT-STR and UT-END header times (MJD-STR and MJD-END), which is the pipeline's
  DATE-AVG converted from TAI to UTC.
- Magnitudes use the primary header MAGZERO (the pipeline's photometric zero point, ADU).
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("ORBITSIFT_CACHE", str(Path(__file__).parent / "cache"))
os.environ.setdefault("ORBITSIFT_CONTACT", "orbitsift precovery script")
import measure_decam as M  # noqa: E402  (installs the Gaia DR3 Query Manager client in orbitsift.images)

IM = M.IM
HSC_PIX = 0.168           # HSC pixel scale ["]
BAD_BITS = ("MP_BAD", "MP_SAT", "MP_NO_DATA", "MP_SUSPECT")


class SIPWCS:
    """TAN-SIP WCS of an HSC CORR image with the pix2world / world2pix interface of orbitsift.images.TPV (0-based)."""

    def __init__(self, h):
        from astropy.wcs import WCS
        self.w = WCS(h, relax=True)

    def pix2world(self, x, y):
        r, d = self.w.all_pix2world(np.asarray(x, float), np.asarray(y, float), 0)
        return r % 360, d

    def world2pix(self, ra, dec):
        ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
        x0, y0 = self.w.wcs_world2pix(ra, dec, 0)               # TAN only: is the point anywhere near this CCD?
        far = (x0 < -300) | (x0 > 2348) | (y0 < -300) | (y0 > 4476)
        x, y = np.full(ra.shape, -1e6), np.full(ra.shape, -1e6)        # far off the CCD (SIP not inverted there)
        if (~far).any():
            x[~far], y[~far] = self.w.all_world2pix(ra[~far], dec[~far], 0)
        return x, y


def open_hsc(path):
    """-> primary header, image header, data (float, bad pixels NaN), WCS, mid-exposure UTC MJD (as orbitsift.images.open_ccd)."""
    from astropy.io import fits
    with fits.open(path) as f:
        h0 = dict(f[0].header)
        h1 = f[1].header
        d = f[1].data.astype(float)
        hm = f[2].header
        mk = f[2].data
        bad = 0
        for b in BAD_BITS:
            if b in hm:
                bad |= 1 << int(hm[b])
        d[(mk & bad) != 0] = np.nan
        w = SIPWCS(h1)
        h1 = dict(h1)
    h0["FILTER"] = h0.get("FILTER01") or h0.get("FILTER")
    h0["DATE-OBS"] = h0.get("DATE-OBS")
    mid = 0.5 * (float(h0["MJD-STR"]) + float(h0["MJD-END"]))
    return h0, h1, d, w, mid


def mask_counts(path, x, y, r=2.0):
    """Number of interpolated (INTRP or CR) pixels within r px of (x, y)."""
    from astropy.io import fits
    with fits.open(path) as f:
        hm, mk = f[2].header, f[2].data
        bits = 0
        for b in ("MP_INTRP", "MP_CR"):
            if b in hm:
                bits |= 1 << int(hm[b])
        xi, yi = int(round(x)), int(round(y))
        sub = mk[yi - 3:yi + 4, xi - 3:xi + 4]
        yy, xx = np.mgrid[yi - 3:yi + 4, xi - 3:xi + 4]
        return int((((sub & bits) != 0) & (np.hypot(xx - x, yy - y) <= r)).sum())


def install():
    IM.open_ccd = open_hsc
    IM.PIX = HSC_PIX


def star_scatter(m):
    """Per-star scatter ["] of the Gaia DR3 offsets about the CCD's median offset (the local WCS check)."""
    S = m.get("stars") or {}
    if not S.get("phot"):
        return None
    ra0, de0 = m["pred"]
    gra, gde, g = IM._gaia_at(ra0, de0, m["mid"])
    P = np.array(S["phot"], float)
    dx, dy = [], []
    for ra, de, _ in P:
        s = np.hypot((gra - ra) * math.cos(math.radians(de)), gde - de) * 3600
        k = int(np.nanargmin(s))
        if s[k] < 1.0:
            dx.append(((ra - gra[k] + 180) % 360 - 180) * math.cos(math.radians(de)) * 3600 - S["dra"])
            dy.append((de - gde[k]) * 3600 - S["ddec"])
    dx, dy = np.array(dx), np.array(dy)
    if len(dx) < 3:
        return None
    return dict(n=len(dx), rms_ra=float(1.4826 * np.median(np.abs(dx))), rms_dec=float(1.4826 * np.median(np.abs(dy))),
                err_median=float(1.2533 * math.hypot(1.4826 * np.median(np.abs(dx)), 1.4826 * np.median(np.abs(dy))) / math.sqrt(len(dx))))


def main():
    install()
    fit = json.load(open(sys.argv[1]))
    pf = M.pred_fn_factory(fit, stn="T09")
    out = []
    for path in sorted(Path(sys.argv[2]).glob("CORR-*.fits")):
        h0, h1, d, w, mid = open_hsc(path)
        a0, d0, C = pf(mid)
        x, y = w.world2pix(a0, d0)
        rec = dict(file=path.name, visit=int(h0.get("EXP-ID", "HSCE0")[4:]) if str(h0.get("EXP-ID", "")).startswith("HSCE") else None,
                   frame=h0.get("FRAMEID"), ccd=h0.get("DET-ID"), filter=h0["FILTER"], exptime=h0["EXPTIME"],
                   mid_mjd=mid, pred=[a0, d0], pred_cov=C.tolist(), pred_xy=[float(x[0]), float(y[0])],
                   magzero=h0.get("MAGZERO"), path=path.name)
        m, st = IM.measure(path, pf)
        rec.update(status="measured" if m.get("err") is None else "not_measured",
                   **{kk: v for kk, v in m.items() if kk not in ("file", "pred", "pred_cov", "stars", "mid")},
                   stars_n=m.get("stars", {}).get("n"), stars_dra=m.get("stars", {}).get("dra"),
                   stars_ddec=m.get("stars", {}).get("ddec"), mid=mid)
        if m.get("err") is None:
            rec["star_scatter"] = star_scatter(m)
            rec["n_intrp"] = mask_counts(path, m["x"], m["y"])
        if st is not None:
            np.save(path.parent / (path.stem + ".stamp.npy"), st[0])
            rec["stamp_pred_xy"], rec["stamp_fit_xy"] = st[1], st[2]
        print(path.name, rec["filter"], f"xy {x[0]:.0f},{y[0]:.0f}", f"S/N forced {m.get('snr_forced', float('nan')):.1f}",
              f"fit {m.get('snr_fit', float('nan')):.1f}", "offset", m.get("offset"), "mag", m.get("mag"),
              "s_ratio", m.get("s_ratio"), "stars", rec["stars_n"], rec.get("star_scatter"), "err", m.get("err"), flush=True)
        out.append(rec)
        json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)
    json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
