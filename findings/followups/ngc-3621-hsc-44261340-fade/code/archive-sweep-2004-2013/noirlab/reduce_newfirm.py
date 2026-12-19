"""NEWFIRM: register 2011 instcal frames (Ks, 2168 Brγ) and 2024 KXs stacks onto a common TAN grid centred on
HSC 44261340, refit astrometry to Gaia DR3, calibrate each frame to 2MASS Ks (Vega), scale to ZP=25 and stack.
Outputs grid/<name>.fits (image, ZP=25 Vega, per-pixel) and frames_newfirm.csv."""
import glob, sys, os, numpy as np, pandas as pd, psutil, warnings
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nf_common import *
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.wcs.utils import fit_wcs_from_points
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from photutils.background import Background2D, MedianBackground
from reproject import reproject_interp
warnings.simplefilter('ignore')
os.makedirs('grid', exist_ok=True)
PIX = 0.4 / 3600; N = 1200
gw = WCS(naxis=2); gw.wcs.ctype = ['RA---TAN', 'DEC--TAN']; gw.wcs.crval = [RA, DEC]
gw.wcs.crpix = [N / 2 + 0.5, N / 2 + 0.5]; gw.wcs.cd = [[-PIX, 0], [0, PIX]]
GH = gw.to_header(); GH['NAXIS'] = 2; GH['NAXIS1'] = N; GH['NAXIS2'] = N
gaia = pd.read_csv('gaia_dr3_8arcmin.csv'); gaia = gaia[(gaia.Gmag < 20.5)]
gc = SkyCoord(gaia.RA_ICRS.values, gaia.DE_ICRS.values, unit='deg')
tm = pd.read_csv('2mass_8arcmin.csv')
def bkgsub(d):
    m = ~np.isfinite(d); d = np.where(m, np.nanmedian(d), d)
    b = Background2D(d, 64, filter_size=3, bkg_estimator=MedianBackground())
    r = d - b.background; r[m] = np.nan; return r
def refit_wcs(d, w):
    _, med, sd = sigma_clipped_stats(d[np.isfinite(d)])
    src = DAOStarFinder(fwhm=3.0, threshold=8 * sd)(np.nan_to_num(d))
    if src is None or len(src) < 10: return w, 0, np.nan
    src = src[np.argsort(-src['flux'])][:300]
    xy = np.array([src['xcentroid'], src['ycentroid']])
    for rad in [6, 2, 0.8]:
        sc = w.pixel_to_world(*xy); idx, sep, _ = sc.match_to_catalog_sky(gc)
        ok = sep.arcsec < rad
        if ok.sum() < 8: return w, int(ok.sum()), np.nan
        w = fit_wcs_from_points(xy[:, ok], gc[idx[ok]], projection='TAN', sip_degree=2 if ok.sum() > 30 else None)
    sc = w.pixel_to_world(*xy); idx, sep, _ = sc.match_to_catalog_sky(gc); ok = sep.arcsec < 0.8
    return w, int(ok.sum()), float(np.median(sep.arcsec[ok]))
def zeropoint(img):
    """img on grid (bkg-subtracted). Aperture r=3" (7.5 px) photometry of 2MASS stars Ks 10.5-14.5 (Qflg A/B in K)."""
    t = tm[(tm.Kmag > 10.5) & (tm.Kmag < 14.5) & tm.Qflg.str[2].isin(['A', 'B']) & (tm.Xflg == 0)]
    x, y = gw.all_world2pix(t.RAJ2000.values, t.DEJ2000.values, 0)
    ok = (x > 20) & (x < N - 20) & (y > 20) & (y < N - 20); t, x, y = t[ok], x[ok], y[ok]
    ap = CircularAperture(np.c_[x, y], 7.5); an = CircularAnnulus(np.c_[x, y], 12, 18)
    f = aperture_photometry(np.nan_to_num(img), ap)['aperture_sum'].data
    from photutils.aperture import ApertureStats
    bk = ApertureStats(img, an).median * ap.area
    f = f - bk; good = (f > 0) & np.isfinite(f)
    zp = t.Kmag.values[good] + 2.5 * np.log10(f[good])
    _, z, s = sigma_clipped_stats(zp, sigma=2.5); return z, s, int(good.sum())
def fwhm(img):
    _, _, sd = sigma_clipped_stats(img[np.isfinite(img)])
    s = DAOStarFinder(fwhm=3.0, threshold=15 * sd, roundlo=-0.3, roundhi=0.3)(np.nan_to_num(img))
    if s is None: return np.nan
    from photutils.morphology import data_properties
    fw = []
    s = s[(s['peak'] > 30 * sd)]
    for xc, yc in zip(np.array(s['xcentroid']), np.array(s['ycentroid'])):
        xi, yi = int(xc), int(yc)
        if 10 < xi < N - 10 and 10 < yi < N - 10:
            c = img[yi - 7:yi + 8, xi - 7:xi + 8]
            if np.isfinite(c).all():
                p = data_properties(c - np.median(img[yi-12:yi+13, xi-12:xi+13])); fw.append(2.355 * np.sqrt(p.semimajor_sigma.value * p.semiminor_sigma.value))
    return float(np.median(fw)) * 0.4 if fw else np.nan
rows = []
def process(fn, kind):
    h = fits.open(fn); p = h[0].header
    if kind == 'instcal':
        i, x0, y0 = find_ext(h)
        if i is None: return
        e = h[i]; d = e.data.astype(float); w = tan_wcs(e.header)
        dq = None
    else:
        e = h[1]; d = e.data.astype(float); w = WCS(e.header)
        ex = fits.open(fn.replace('_osi_', '_ose_'))[1].data
        d[ex < 0.3 * ex.max()] = np.nan
    d = bkgsub(d)
    w, nm, rms = refit_wcs(d, w)
    hdr = w.to_header(relax=True); hdr['NAXIS'] = 2; hdr['NAXIS1'] = d.shape[1]; hdr['NAXIS2'] = d.shape[0]
    img, fp = reproject_interp((d, w), GH, shape_out=(N, N))
    img[fp < 0.99] = np.nan
    z, zs, nz = zeropoint(img)
    img = img * 10 ** (-0.4 * (z - 25))
    _, _, sd = sigma_clipped_stats(img[np.isfinite(img)])
    fw = fwhm(img)
    tag = os.path.basename(fn).split('.')[0]
    fits.writeto(f'grid/{tag}.fits', img.astype(np.float32), gw.to_header(), overwrite=True)
    r = dict(file=os.path.basename(fn), kind=kind, filter=p['FILTER'], dateobs=p['DATE-OBS'], exptime=p['EXPTIME'], nmatch=nm, astrom_rms=rms,
             zp=z, zp_sig=zs, nzp=nz, sky_sigma_zp25=sd, fwhm_arcsec=fw)
    print(r, flush=True); rows.append(r)
if __name__ == '__main__':
    for fn in sorted(glob.glob('data/tu*.fits.fz')):
        if len(fits.open(fn)) < 5: continue
        process(fn, 'instcal')
    for fn in sorted(glob.glob('data/c4n_*_osi_*.fits.fz')):
        process(fn, 'stack')
    pd.DataFrame(rows).to_csv('frames_newfirm.csv', index=False)
