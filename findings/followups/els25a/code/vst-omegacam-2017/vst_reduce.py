"""Minimal reduction of one OmegaCAM CCD (raw ESO frame) and a Gaia DR3 astrometric solution near ELS25A's prediction.

1. CCD = the extension whose header WCS holds the prediction (ESO_CCD_#69 for the 2017-11-17 r exposures).
2. Bias: row-by-row median of the serial overscan (last 48 columns), prescan (first 48) and overscan trimmed.
   No flat field (the analysis is differential within ~1': a local background and the scene model absorb
   large-scale response; pixel-to-pixel response ~1% is below the sky noise).
3. Astrometry: Gaia DR3 stars (G 16-20.5, proper motion to the epoch) within 6' of the prediction, Gaussian
   centroids, an affine fit pixel -> gnomonic (xi, eta) about the predicted place, iterated with 3-sigma clipping.
4. Time: DATE-OBS / MJD-OBS (exposure start, UTC) + EXPTIME / 2.
Writes OUT_DIR/<name>_ccd.fits (trimmed, bias-subtracted image; header with the affine WCS as CD/CRVAL/CRPIX
TAN, MJD_MID, FWHM) and a JSON line with the fit statistics.

python vst_reduce.py TRACK.npz OUT_DIR raw.fits.fz ...
"""
import json, math, sys, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
sys.path.insert(0, str(Path(__file__).resolve().parent))
from els_track import NTrack
from cfht_forced import gaia, centroid

warnings.simplefilter("ignore")


def gnomonic(ra, dec, ra0, dec0):
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / c
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    return np.degrees(xi), np.degrees(eta)


def one(path, tr, out_dir):
    h = fits.open(path)
    P = h[0].header
    t0 = P["MJD-OBS"]
    exp = P["EXPTIME"]
    tm = t0 + exp / 2 / 86400
    u = tr.clones(np.array([tm]), 1)
    ra0 = float(np.degrees(np.arctan2(u[0, 0, 1], u[0, 0, 0])) % 360)
    de0 = float(np.degrees(np.arcsin(u[0, 0, 2])))
    ext = None
    for i in range(1, len(h)):
        w = WCS(h[i].header)
        x, y = w.all_world2pix(ra0, de0, 0)
        if 48 + 60 < x < 48 + 2048 - 60 and 60 < y < 4100 - 60:
            ext = i
            break
    if ext is None:                       # the prediction falls in a gap between CCDs (KiDS dithers)
        print(json.dumps(dict(file=Path(path).name, off_chip=True, pred_ra=ra0, pred_dec=de0, mjd_mid=tm)))
        return dict(file=Path(path).name, off_chip=True, pred_ra=ra0, pred_dec=de0, mjd_mid=tm)
    hh = h[ext].header
    raw = h[ext].data.astype(float)
    pre, ovs = hh["HIERARCH ESO DET OUT1 PRSCX"], hh["HIERARCH ESO DET OUT1 OVSCX"]
    nx, ny = hh["HIERARCH ESO DET OUT1 NX"], hh["HIERARCH ESO DET OUT1 NY"]
    bias = np.median(raw[:, pre + nx + 4:pre + nx + ovs - 2], axis=1)
    img = (raw - bias[:, None])[:ny, pre:pre + nx]
    w = WCS(hh)
    xp, yp = (float(v) for v in w.all_world2pix(ra0, de0, 0))
    xp -= pre
    # Gaia stars and centroids, with a coarse shift found by trying a grid of offsets (header WCS ~ few arcsec)
    jy = 2000.0 + (tm - 51544.5) / 365.25
    G = gaia(ra0, de0, 6.0 / 60, jy)
    gpix = np.array([[float(v) for v in w.all_world2pix(a, d, 0)] for a, d, _ in G]) - [pre, 0]
    from scipy import ndimage
    sm = ndimage.gaussian_filter(img, 1.5)
    bgm, bgs = np.median(sm), 1.4826 * np.median(np.abs(sm - np.median(sm)))
    pk = (sm == ndimage.maximum_filter(sm, 9)) & (sm > bgm + 8 * bgs)
    py, px = np.nonzero(pk)
    votes = []
    for gx, gy in gpix:
        m = (np.abs(px - gx) < 150) & (np.abs(py - gy) < 150)
        votes += list(zip(px[m] - gx, py[m] - gy))
    V2 = np.array(votes)
    Hh, xe, ye = np.histogram2d(V2[:, 0], V2[:, 1], bins=300, range=[[-150, 150], [-150, 150]])
    Hh = ndimage.uniform_filter(Hh, 3)
    i, j = np.unravel_index(np.argmax(Hh), Hh.shape)
    sx, sy = (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2
    rows, fw = [], []
    for (gx, gy), (a, d, gm) in zip(gpix, G):
        c = centroid(img, gx + sx, gy + sy)
        if c and abs(c[0] - gx - sx) < 3 and abs(c[1] - gy - sy) < 3:
            rows.append((c[0], c[1], a, d))
            fw.append(c[2])
    R = np.array(rows)
    xi, eta = gnomonic(R[:, 2], R[:, 3], ra0, de0)
    # affine fit on stars within 4' of the prediction (6' only when fewer than 10 are found): smaller distortion
    near = np.hypot(xi, eta) * 60 < 4.0
    keep = near.copy() if near.sum() >= 10 else np.ones(len(R), bool)
    base = keep.copy()
    for _ in range(4):
        A = np.c_[R[keep, 0] - xp, R[keep, 1] - yp, np.ones(keep.sum())]
        cx_, *_ = np.linalg.lstsq(A, xi[keep], rcond=None)
        cy_, *_ = np.linalg.lstsq(A, eta[keep], rcond=None)
        Af = np.c_[R[:, 0] - xp, R[:, 1] - yp, np.ones(len(R))]
        res = np.hypot(Af @ cx_ - xi, Af @ cy_ - eta) * 3600
        s = np.sqrt(np.mean(res[keep] ** 2) / 2)
        keep = base & (res < max(3 * s * math.sqrt(2), 0.1))
    # WCS: (xi, eta) = CD @ (x - x_ref, y - y_ref) + (cx_[2], cy_[2]); write as TAN with CRVAL = predicted place
    CD = np.array([[cx_[0], cx_[1]], [cy_[0], cy_[1]]])
    off = np.linalg.solve(CD, -np.array([cx_[2], cy_[2]]))    # pixel offset where xi = eta = 0
    hdr = fits.Header()
    hdr.update(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=ra0, CRVAL2=de0, CRPIX1=xp + off[0] + 1, CRPIX2=yp + off[1] + 1,
               CD1_1=CD[0, 0], CD1_2=CD[0, 1], CD2_1=CD[1, 0], CD2_2=CD[1, 1], MJD_STA=t0, MJD_MID=tm, EXPTIME=exp,
               FWHM_PIX=float(np.median(fw)), AST_RMS=float(s), AST_N=int(keep.sum()), CCD=hh.get("EXTNAME"),
               AIRMASS=P.get("HIERARCH ESO TEL AIRM START"))
    name = Path(path).name.replace(".fits.fz", "")
    fits.PrimaryHDU(img.astype(np.float32), hdr).writeto(Path(out_dir) / f"{name}_ccd.fits", overwrite=True)
    pix = math.sqrt(abs(np.linalg.det(CD))) * 3600
    info = dict(file=name, ccd=hh.get("EXTNAME"), mjd_start=t0, mjd_mid=tm, exptime=exp, n_gaia=int(keep.sum()),
                ast_rms_arcsec=float(s), fwhm_arcsec=float(np.median(fw)) * pix, pix_arcsec=pix, pred_ra=ra0, pred_dec=de0)
    print(json.dumps(info))
    return info


if __name__ == "__main__":
    tr = NTrack(sys.argv[1], stn="309")
    Path(sys.argv[2]).mkdir(exist_ok=True)
    out = [one(p, tr, sys.argv[2]) for p in sys.argv[3:]]
    (Path(sys.argv[2]) / "reduce.json").write_text(json.dumps(out, indent=1))
