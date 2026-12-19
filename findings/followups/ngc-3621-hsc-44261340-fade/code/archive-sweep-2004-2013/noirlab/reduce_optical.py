"""Raw CTIO 0.9m (cfccd Tek2K) and CTIO 4m Mosaic-2 frames: overscan-subtract and trim (no flat available in
the position-based file list), plate-solve against Gaia DR3, check whether the target lands on the detector,
and resample onto the Legacy Survey DR10 cutout grid (0.262"/px, 1400x1400 centred on the target).
Writes ogrid/<tag>.fits (e-, background-subtracted) and frames_optical.csv."""
import glob, os, sys, re, numpy as np, pandas as pd, psutil, warnings
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nf_common import RA, DEC, tan_wcs
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.wcs.utils import fit_wcs_from_points
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from photutils.background import Background2D, MedianBackground
from reproject import reproject_interp
warnings.simplefilter('ignore')
os.makedirs('ogrid', exist_ok=True)
LSH = fits.getheader('lsdr10/ls_dr10_r.fits'); LSW = WCS(LSH); NLS = LSH['NAXIS1']
gaia = pd.read_csv('gaia_dr3_8arcmin.csv')
import requests, io
def gaia_wide(ra, dec, rad_arcmin=12):
    fn = f'gaia_{ra:.3f}_{dec:.3f}_{rad_arcmin}.csv'
    if os.path.exists(fn): return pd.read_csv(fn)
    from astroquery.vizier import Vizier
    import astropy.units as u
    v = Vizier(row_limit=-1, columns=['RA_ICRS', 'DE_ICRS', 'Gmag']); v.VIZIER_SERVER = 'vizier.cfa.harvard.edu'
    t = v.query_region(SkyCoord(ra, dec, unit='deg'), radius=rad_arcmin * u.arcmin, catalog='I/355/gaiadr3')[0].to_pandas()
    t.to_csv(fn, index=False); return t
def sec(s):
    a = [int(v) for v in re.findall(r'\d+', s)]; return slice(a[2] - 1, a[3]), slice(a[0] - 1, a[1])
def ccd09(fn):
    h = fits.open(fn); e = h[1]; p = e.header; raw = e.data.astype(float)
    out = np.full((2046, 2088), np.nan)
    for a in ['11', '12', '21', '22']:
        ys, xs = sec(p['TSEC' + a]); bys, bxs = sec(p['BSEC' + a]); dys, dxs = sec(p['DSEC' + a]); cys, cxs = sec(p['CSEC' + a])
        ov = np.median(raw[bys, bxs][:, 4:-4], axis=1)[:, None]
        g = p.get('GTGAIN' + a, 1.5)
        blk = (raw[ys, xs] - ov[(ys.start - bys.start):(ys.stop - bys.start)] if False else raw[ys, xs] - np.median(raw[bys, bxs][:, 4:-4])) * g
        oy = ys.start - dys.start + cys.start; ox = xs.start - dxs.start + cxs.start
        out[oy:oy + blk.shape[0], ox:ox + blk.shape[1]] = blk
    return out, p, None
def solve_blind(img, ra0, dec0, scale, gcat, search_pix=2500, binpix=4):
    _, _, sd = sigma_clipped_stats(img[np.isfinite(img)])
    s = DAOStarFinder(fwhm=4.0, threshold=10 * sd)(np.where(np.isfinite(img), img, np.nanmedian(img)) - np.nanmedian(img))
    s = s[np.argsort(-np.array(s['flux']))][:150]; xy = np.c_[np.array(s['xcentroid']), np.array(s['ycentroid'])]
    g = gcat[gcat.Gmag < 19.5]
    best = None
    for flipx in [1, -1]:
        for rot in [0, 90, 180, 270]:
            th = np.radians(rot); c, sn = np.cos(th), np.sin(th)
            cd = scale / 3600 * np.array([[-flipx * c, -sn], [-flipx * sn * -1, c]])
            w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [ra0, dec0]
            w.wcs.crpix = [img.shape[1] / 2, img.shape[0] / 2]
            w.wcs.cd = scale / 3600 * np.array([[-flipx * c, sn], [-flipx * sn, -c]]) * np.array([[1, 1], [1, 1]]) if False else np.array([[-c, sn], [sn, c]]) @ np.diag([flipx, 1]) * scale / 3600
            gx, gy = w.all_world2pix(g.RA_ICRS.values, g.DE_ICRS.values, 0)
            dx = (gx[None, :] - xy[:, 0:1]).ravel(); dy = (gy[None, :] - xy[:, 1:2]).ravel()
            k = (np.abs(dx) < search_pix) & (np.abs(dy) < search_pix)
            H, xe, ye = np.histogram2d(dx[k], dy[k], bins=int(2 * search_pix / binpix), range=[[-search_pix, search_pix]] * 2)
            i = np.unravel_index(H.argmax(), H.shape)
            sc = H[i]
            if best is None or sc > best[0]: best = (sc, w, (xe[i[0]] + binpix / 2, ye[i[1]] + binpix / 2), flipx, rot)
    sc, w, (ox, oy), fx, rot = best
    w.wcs.crpix = [w.wcs.crpix[0] - ox, w.wcs.crpix[1] - oy]
    return refine(xy, w, g), int(sc), fx, rot
def shift_refine(xy, w, g, search_pix=600, binpix=4):
    g = g[g.Gmag < 20]
    gx, gy = w.all_world2pix(g.RA_ICRS.values, g.DE_ICRS.values, 0)
    dx = (gx[None, :] - xy[:, 0:1]).ravel(); dy = (gy[None, :] - xy[:, 1:2]).ravel()
    k = (np.abs(dx) < search_pix) & (np.abs(dy) < search_pix)
    H, xe, ye = np.histogram2d(dx[k], dy[k], bins=int(2 * search_pix / binpix), range=[[-search_pix, search_pix]] * 2)
    i = np.unravel_index(H.argmax(), H.shape)
    w = w.deepcopy(); w.wcs.crpix = [w.wcs.crpix[0] - xe[i[0]] - binpix / 2, w.wcs.crpix[1] - ye[i[1]] - binpix / 2]
    return refine(xy, w, g, radii=(15, 8, 4, 2, 1.0))
def refine(xy, w, g, radii=(4, 2, 1.0)):
    gc = SkyCoord(g.RA_ICRS.values, g.DE_ICRS.values, unit='deg')
    for rad in radii:
        sc = w.pixel_to_world(xy[:, 0], xy[:, 1]); idx, sep, _ = sc.match_to_catalog_sky(gc); ok = sep.arcsec < rad
        if ok.sum() < 6: return w, int(ok.sum()), np.nan
        w = fit_wcs_from_points(xy[ok].T, gc[idx[ok]], projection='TAN', sip_degree=2 if ok.sum() > 25 else None)
    sc = w.pixel_to_world(xy[:, 0], xy[:, 1]); idx, sep, _ = sc.match_to_catalog_sky(gc); ok = sep.arcsec < 1.0
    return w, int(ok.sum()), float(np.median(sep.arcsec[ok]))
def bkgsub(d, box=64):
    m = ~np.isfinite(d); dd = np.where(m, np.nanmedian(d), d)
    b = Background2D(dd, box, filter_size=3, bkg_estimator=MedianBackground())
    r = d - b.background; r[m] = np.nan; return r, float(np.median(b.background))
rows = []
def finish(tag, img, w, meta):
    x, y = w.all_world2pix(RA, DEC, 0); ny, nx = img.shape
    on = bool(np.isfinite(x) and 15 < x < nx - 15 and 15 < y < ny - 15 and np.isfinite(img[int(y), int(x)]))
    meta.update(target_x=float(x), target_y=float(y), on_detector=on)
    if on:
        sub, sky = bkgsub(img)
        _, _, sd = sigma_clipped_stats(sub[np.isfinite(sub)]); meta.update(sky_e=sky, sky_sigma_e=float(sd))
        r, fp = reproject_interp((sub, w), LSH, shape_out=(NLS, NLS)); r[fp < 0.99] = np.nan
        fits.writeto(f'ogrid/{tag}.fits', r.astype(np.float32), LSW.to_header(), overwrite=True)
    print(meta, flush=True); rows.append(meta)
def do09(fn):
    img, p, _ = ccd09(fn)
    c = SkyCoord(p['RA'], p['DEC'], unit=('hourangle', 'deg'))
    g = gaia_wide(c.ra.deg, c.dec.deg, 14)
    (w, nm, rms), sc, fx, rot = solve_blind(img, c.ra.deg, c.dec.deg, 0.396, g)
    meta = dict(file=os.path.basename(fn), inst='ct09m', date=p['DATE-OBS'][:19], filter=p['FILTERS'].split()[-1], exptime=p['EXPTIME'],
                object=p['OBJECT'], nmatch=nm, astrom_rms=rms, hist_peak=sc, flip=fx, rot=rot)
    cen = w.pixel_to_world(img.shape[1] / 2, img.shape[0] / 2); meta.update(ra_cen=cen.ra.deg, dec_cen=cen.dec.deg)
    finish(os.path.basename(fn).split('.')[0], img, w, meta)
def domosaic(fn):
    h = fits.open(fn); p0 = h[0].header
    for e in h[1:]:
        p = e.header; w0 = tan_wcs(p)
        ys, xs = sec(p['DATASEC']); bys, bxs = sec(p['BIASSEC'])
        x, y = w0.all_world2pix(RA, DEC, 0)
        if not (xs.start - 60 < x < xs.stop + 60 and ys.start - 60 < y < ys.stop + 60): continue
        raw = e.data.astype(float); ov = np.median(raw[:, bxs][:, 3:-3], axis=1)[:, None]
        img = np.full(raw.shape, np.nan); img[ys, xs] = (raw[ys, xs] - ov[ys]) * p['GAIN']
        img[img > 60000 * p['GAIN'] - 2000] = np.nan
        _, _, sd = sigma_clipped_stats(img[np.isfinite(img)])
        s = DAOStarFinder(fwhm=5.0, threshold=4 * sd)(np.where(np.isfinite(img), img, np.nanmedian(img)) - np.nanmedian(img))
        s = s[np.argsort(-np.array(s['flux']))][:150]; xy = np.c_[np.array(s['xcentroid']), np.array(s['ycentroid'])]
        w, nm, rms = shift_refine(xy, w0, gaia_wide(RA, DEC, 14), search_pix=1200, binpix=30)
        if nm < 10:
            cen = w0.pixel_to_world(img.shape[1] / 2, img.shape[0] / 2)
            (w, nm, rms), sc, fx, rot = solve_blind(img, cen.ra.deg, cen.dec.deg, 0.267, gaia_wide(RA, DEC, 14), search_pix=1500)
        meta = dict(file=os.path.basename(fn) + f'[{e.name}]', inst='mosaic_2', date=p0['DATE-OBS'][:19], filter='R_Harris', exptime=p0['EXPTIME'],
                    object=p0['OBJECT'], nmatch=nm, astrom_rms=rms, ext=e.name, ra_cen=np.nan, dec_cen=np.nan)
        finish(os.path.basename(fn).split('.')[0] + '_' + e.name, img, w, meta)
if __name__ == '__main__':
    files = sys.argv[1:]
    for fn in files:
        try:
            (domosaic if os.path.basename(fn).startswith('ct20') else do09)(fn)
        except Exception as ex:
            print('FAIL', fn, repr(ex), flush=True); rows.append(dict(file=os.path.basename(fn), error=repr(ex)))
    out = 'frames_optical.csv'
    old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame()
    new = pd.DataFrame(rows)
    if len(old): old = old[~old.file.isin(new.file)]
    pd.concat([old, new]).to_csv(out, index=False)
