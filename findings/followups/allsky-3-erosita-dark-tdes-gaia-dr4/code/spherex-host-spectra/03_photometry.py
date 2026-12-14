"""PSF forced photometry of each host (plus CatWISE neighbours) on every SPHEREx L2 cutout.

Model per cutout: sum_k A_k * ePSF(x - x_k, y - y_k) + (c0 + c1*dx + c2*dy), weighted by the VARIANCE plane,
bad-flagged pixels excluded.  Positions fixed from Gaia DR3 / CatWISE2020.  Flux = A * pixel solid angle.
"""
import sys, os, glob, warnings, logging
warnings.filterwarnings('ignore')
import numpy as np, psutil, pyvo
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from astropy import log as _alog; _alog.setLevel('ERROR')
from scipy.ndimage import map_coordinates
from scipy.interpolate import RegularGridInterpolator
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
BASE = Path(__file__).resolve().parent                      # committed inputs/outputs live here
WORK = Path(os.environ.get('SPHEREX_WORK', BASE / 'work'))  # downloaded cutouts (~260 MB, not committed)
sys.path.insert(0, str(BASE)); from targets import TARGETS

BAD = sum(1 << b for b in (0, 1, 2, 6, 7, 9, 10, 11, 15, 17, 19, 20, 22, 23, 24, 25, 26, 27, 28))
MERGE_ARCSEC = 4.5      # CatWISE sources this close to the host are treated as part of the host blend
W1_LIMIT = 17.5         # neighbours fainter than this (Vega) are ignored

def neighbours(k, t):
    fn = f'{BASE}/neighbours_{k}.csv'
    if os.path.exists(fn):
        c = Table.read(fn); c['in_host_blend'] = np.array(c['in_host_blend']).astype(str) == 'True'; return c
    s = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
    c = s.search(f"SELECT source_name, ra, dec, w1mpro, w2mpro FROM catwise_2020 WHERE "
                 f"CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{t['ra']},{t['dec']},0.03))=1").to_table()
    c = c[c['w1mpro'] < W1_LIMIT]
    sep = 3600 * np.hypot((c['ra'] - t['ra']) * np.cos(np.radians(t['dec'])), c['dec'] - t['dec'])
    c['sep_arcsec'] = sep
    c['in_host_blend'] = sep < MERGE_ARCSEC
    c.write(fn, overwrite=True)
    return c

def native_psf(epsf_os, os_fac, x0, y0, ny, nx):
    """Evaluate oversampled ePSF at native pixel centres for a source at (x0, y0) (0-based)."""
    c = (epsf_os.shape[0] - 1) / 2
    yy, xx = np.mgrid[0:ny, 0:nx]
    u = c + os_fac * (xx - x0); v = c + os_fac * (yy - y0)
    vals = map_coordinates(epsf_os, [v.ravel(), u.ravel()], order=3, mode='constant', cval=0.0).reshape(ny, nx)
    return vals * os_fac ** 2

def do_frame(args):
    fn, k, srcs = args
    t = TARGETS[k]
    try:
        h = fits.open(fn)
        hd = h['IMAGE'].header
        img = h['IMAGE'].data.astype(float); var = h['VARIANCE'].data.astype(float); flg = h['FLAGS'].data
        ny, nx = img.shape
        w = WCS(hd)
        xs, ys = w.all_world2pix(srcs['ra'], srcs['dec'], 0)
        xt, yt = xs[0], ys[0]
        if not (1 <= xt <= nx - 2 and 1 <= yt <= ny - 2): return None
        xa, ya = xt + 1 - hd['CRPIX1A'], yt + 1 - hd['CRPIX2A']   # 0-based active detector coords
        # wavelength / bandwidth from the spectral WCS lookup table (1-based grid)
        ww = h['WCS-WAVE'].data
        gx = ww['X'][0].astype(float); gy = ww['Y'][0].astype(float); vals = ww['VALUES'][0]  # [iy, ix, 2]
        lam = RegularGridInterpolator((gy, gx), vals[..., 0])([ya + 1, xa + 1])[0]
        dlam = RegularGridInterpolator((gy, gx), vals[..., 1])([ya + 1, xa + 1])[0]
        # ePSF of the zone containing the host
        e = h['EPSF'].data; eh = h['EPSF'].header
        d2 = (e['XCENTER'] - xa) ** 2 + (e['YCENTER'] - ya) ** 2
        ep = e['EPSF'][np.argmin(d2)]
        osf = eh['OVSMPX']
        # pixel solid angle at host from the full (SIP) WCS
        r0 = np.array(w.all_pix2world([[xt, yt], [xt + 1, yt], [xt, yt + 1]], 0))
        cosd = np.cos(np.radians(r0[0, 1]))
        j = np.array([[(r0[1, 0] - r0[0, 0]) * cosd, (r0[2, 0] - r0[0, 0]) * cosd],
                      [r0[1, 1] - r0[0, 1], r0[2, 1] - r0[0, 1]]])
        omega = abs(np.linalg.det(j)) * (np.pi / 180) ** 2   # sr per pixel
        # design matrix: sources whose centre lies within the cutout + 3 px
        use = (xs > -3) & (xs < nx + 2) & (ys > -3) & (ys < ny + 2); use[0] = True
        cols = [native_psf(ep, osf, xs[i], ys[i], ny, nx) for i in np.where(use)[0]]
        yy, xx = np.mgrid[0:ny, 0:nx]
        cols += [np.ones((ny, nx)), (xx - nx / 2) / nx, (yy - ny / 2) / ny]
        good = ((flg & BAD) == 0) & np.isfinite(img) & np.isfinite(var) & (var > 0)
        # require the host core (pixels within 1.5 px) to be mostly unflagged
        core = np.hypot(xx - xt, yy - yt) < 1.5
        if good[core].sum() < 0.6 * core.sum(): return None
        nps = len(cols) - 3
        keepc = [0] + [i for i in range(1, nps) if cols[i][good].sum() > 0.25] + list(range(nps, len(cols)))
        cols = [cols[i] for i in keepc]
        M = np.array([c[good] for c in cols]).T
        wgt = 1 / np.sqrt(var[good])
        A, *_ = np.linalg.lstsq(M * wgt[:, None], img[good] * wgt, rcond=None)
        cov = np.linalg.pinv((M * wgt[:, None]).T @ (M * wgt[:, None]))
        resid = (img[good] - M @ A) * wgt
        dof = max(good.sum() - M.shape[1], 1)
        chi2r = float((resid ** 2).sum() / dof)
        conv = omega * 1e12   # (MJy/sr * pix) -> uJy
        f = A[0] * conv; fe = np.sqrt(cov[0, 0]) * conv
        return dict(file=os.path.basename(fn), mjd=hd['MJD-AVG'], det=hd['DETECTOR'], lam=lam, dlam=dlam,
                    flux_ujy=f, err_ujy=fe, chi2r=chi2r, ngood=int(good.sum()), nsrc=len(cols) - 3,
                    xt=xt, yt=yt, xa=xa, ya=ya, bg=A[-3], ncore=int(good[core].sum()),
                    collection='qr3' if 'qr' in fn.split('level2_')[0] or '/qr' in fn else 'dr1')
    except Exception as ex:
        return dict(file=os.path.basename(fn), error=repr(ex))

if __name__ == '__main__':
    psutil.Process().nice(getattr(psutil, 'BELOW_NORMAL_PRIORITY_CLASS', 10))  # run at low priority
    for k, t in TARGETS.items():
        nb = neighbours(k, t)
        others = nb[~nb['in_host_blend']]
        srcs = Table(dict(ra=np.r_[t['ra'], others['ra']], dec=np.r_[t['dec'], others['dec']]))
        print(k, 'host-blend CatWISE:', list(nb[nb['in_host_blend']]['source_name']), 'neighbours:', len(others), flush=True)
        files = sorted(glob.glob(f'{WORK}/cutouts/{k}/*_cut.fits'))
        fr = Table.read(f'{BASE}/frames_{k}.csv')
        coll = {os.path.basename(u).replace('.fits', '_cut.fits'): c for u, c in zip(fr['uri'], fr['obs_collection'])}
        with ProcessPoolExecutor(6) as ex:
            res = list(ex.map(do_frame, [(f, k, srcs) for f in files], chunksize=8))
        errs = [r for r in res if r and 'error' in r]
        rows = [r for r in res if r and 'error' not in r]
        for r in rows: r['collection'] = coll.get(r['file'], '?')
        out = Table(rows); out.sort('lam')
        out.write(f'{BASE}/phot_{k}.csv', overwrite=True)
        print(k, 'frames', len(files), 'measured', len(rows), 'errors', len(errs), errs[:2], flush=True)
