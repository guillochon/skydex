"""Forced measurements of GCT0098 on archival DECam InstCal CCDs at the N-body prediction.

    python measure_decam.py fit.json targets.csv out.json CCD_DIR

targets.csv: file,md5 (one InstCal ooi file per exposure). For each exposure:
 1. the archive header service gives every CCD's TPV WCS; the CCD holding the prediction is chosen
    (>= 15 px from the edges);
 2. that CCD alone is retrieved from the archive (hdus=0,k);
 3. orbitsift.images.measure (OrbitSift v0.1.0, the code behind the discovery astrometry): forced PSF flux at
    the prediction, a Gaussian PSF fit started at the matched-filter peak inside the 3-sigma ellipse, and the
    position tied to Gaia DR3 (proper motions to the epoch) by the median offset of G 17-20.3 stars within 0.07 deg;
 4. static check: forced S/N at the measured position on the other exposures' CCDs of the same sky, when they
    cover it.
Mid-exposure UTC = DATE-OBS + EXPTIME/2 (orbitsift.images.open_ccd).
"""
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from astropy.time import Time

import os
os.environ.setdefault("ORBITSIFT_CACHE", str(Path(__file__).parent / "cache"))
os.environ.setdefault("ORBITSIFT_CONTACT", "orbitsift precovery script")
from orbitsift import images as IM  # noqa: E402

import predict as P  # noqa: E402

import archive_util as AU  # noqa: E402

GAIA_CACHE = Path(__file__).parent / "cache" / "gaia_qm"


def gaia_stars_qm(ra, dec, radius=0.07, gmax=20.5):
    """Gaia DR3 stars through Data Lab's Query Manager (archive_util.datalab_sql): Data Lab's TAP service, which
    orbitsift.images.gaia_stars uses, failed every query with JDBC pool errors on 2026-12-10. Same columns."""
    GAIA_CACHE.mkdir(parents=True, exist_ok=True)
    f = GAIA_CACHE / f"{ra:.4f}_{dec:.4f}_{radius:g}_{gmax:g}.json"
    if f.exists():
        rows = json.loads(f.read_text())
    else:
        rows = AU.datalab_sql("SELECT ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaia_dr3.gaia_source WHERE "
                                f"q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, {radius}) AND phot_g_mean_mag < {gmax}")
        f.write_text(json.dumps(rows))
    g = lambda k: np.array([float(r[k]) if r[k] not in ("", None) else np.nan for r in rows])  # noqa: E731
    return dict(ra=g("ra"), dec=g("dec"), pmra=g("pmra"), pmdec=g("pmdec"), g=g("phot_g_mean_mag"))


IM.gaia_stars = gaia_stars_qm

HDR = AU.HEADER
RET = AU.RETRIEVE


get = AU.get


def pred_fn_factory(fit, stn="W84"):
    cache = {}

    def fn(mid):
        if mid not in cache:
            t = Time([mid], format="mjd", scale="utc")
            ra, de, *_ = P.clone_track(fit, t, n=400, stn=stn)
            dx = ((ra[0] - ra[0, 0] + 180) % 360 - 180) * math.cos(math.radians(de[0, 0])) * 3600
            dy = (de[0] - de[0, 0]) * 3600
            C = np.cov(np.vstack([dx[1:], dy[1:]]))
            cache[mid] = (float(ra[0, 0]), float(de[0, 0]), C)
        return cache[mid]
    return fn


def main():
    fit = json.load(open(sys.argv[1]))
    targets = list(csv.DictReader(open(sys.argv[2])))
    ccd_dir = Path(sys.argv[4])
    ccd_dir.mkdir(parents=True, exist_ok=True)
    pf = pred_fn_factory(fit)
    out = []
    for tg in targets:
        hdrs = json.loads(get(HDR.format(md5=tg["md5"])))
        h0 = hdrs[0]
        mid = Time(h0["DATE-OBS"], scale="utc").mjd + h0["EXPTIME"] / 2 / 86400
        a0, d0, C = pf(mid)
        best = None
        for k, h in enumerate(hdrs[1:], start=1):
            if "CRVAL1" not in h or "NAXIS1" not in h:
                continue
            x, y = IM.TPV(h).world2pix(a0, d0)
            x, y = float(x[0]), float(y[0])
            m = min(x, y, h["NAXIS1"] - 1 - x, h["NAXIS2"] - 1 - y)
            if np.isfinite(m) and (best is None or m > best[0]):
                best = (m, k, h.get("CCDNUM"), h.get("DETPOS"), x, y)
        rec = dict(file=tg["file"], md5=tg["md5"], date_obs=h0["DATE-OBS"], exptime=h0["EXPTIME"],
                   filter=str(h0.get("FILTER", ""))[:1], propid=h0.get("PROPID"), observer=h0.get("OBSERVER"),
                   mid_mjd=mid, pred=[a0, d0], pred_cov=C.tolist())
        if best is None or best[0] < 15:
            rec.update(status="off_ccd", edge_margin_px=None if best is None else best[0],
                       detpos=None if best is None else best[3])
            print(tg["file"], "prediction not on a CCD", None if best is None else f"margin {best[0]:.0f} px {best[3]}", flush=True)
            out.append(rec)
            continue
        _, k, ccdnum, detpos, x, y = best
        path = ccd_dir / f"{tg['file'].replace('.fits.fz', '')}_{k}.fits"
        if not path.exists():
            b = get(RET.format(md5=tg["md5"], k=k))
            if not b.startswith(b"SIMPLE"):
                rec.update(status="not_retrieved")
                out.append(rec)
                print(tg["file"], "not retrieved", flush=True)
                continue
            path.write_bytes(b)
        m, st = IM.measure(path, pf)
        rec.update(status="measured", hdu=k, ccdnum=ccdnum, detpos=detpos, path=path.as_posix(),
                   **{kk: v for kk, v in m.items() if kk not in ("file", "pred", "pred_cov", "stars")},
                   stars_n=m.get("stars", {}).get("n"), stars_dra=m.get("stars", {}).get("dra"),
                   stars_ddec=m.get("stars", {}).get("ddec"))
        if st is not None:
            np.save(path.with_suffix(".stamp.npy"), st[0])
            rec["stamp_pred_xy"], rec["stamp_fit_xy"] = st[1], st[2]
        print(tg["file"], detpos, f"S/N forced {m.get('snr_forced', float('nan')):.1f} fit {m.get('snr_fit', float('nan')):.1f}",
              f"offset {m.get('offset')}", f"mag {m.get('mag')}", f"stars {rec['stars_n']}", flush=True)
        out.append(rec)
        json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)
    json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
