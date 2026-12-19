"""Stack registered optical frames per (instrument, night, filter), PSF-match to Legacy Survey DR10 coadd
(post-2014 DECam reference, nanomaggies, AB ZP 22.5) and measure forced PSF flux + empirical noise at the target."""
import numpy as np, pandas as pd, json, psutil, os, sys
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from nf_common import RA, DEC
import diffphot as dp
from photutils.background import Background2D, MedianBackground
MU, EBV = 29.11, 0.071
A = dict(g=3.237, r=2.176, i=1.595, V=2.742, B=3.626, R=2.169, I=1.505)   # A/E(B-V), Schlafly & Finkbeiner 2011 (DECam / Landolt)
REFB = dict(b='g', v='gr', r='r', R_Harris='r', i='i')
ABVEGA = dict(g=0.0, gr=0.0, r=0.21, i=0.45)   # approx. m_AB - m_Vega for the matching Johnson/Cousins band (B~-0.1, V~0, R~0.21, I~0.45)
LSH = fits.getheader('lsdr10/ls_dr10_r.fits'); W = WCS(LSH)
X0, Y0 = [float(v) for v in W.all_world2pix(RA, DEC, 0)]
def lsref(b):
    def one(c):
        d = fits.getdata(f'lsdr10/ls_dr10_{c}.fits').astype(float)
        return d - Background2D(d, 64, filter_size=3, bkg_estimator=MedianBackground()).background
    return one('g') * 0.5 + one('r') * 0.5 if b == 'gr' else one(b)
fr = pd.read_csv('frames_optical.csv')
fr = fr[fr.on_detector == True].copy(); fr['night'] = fr.date.str[:10]
fr['good'] = (fr.nmatch >= 15) & (fr.astrom_rms < 0.5)
refs = {}
GA = pd.read_csv('gaia_dr3_8arcmin.csv')
from astropy.coordinates import SkyCoord
_c = SkyCoord(GA.RA_ICRS.values, GA.DE_ICRS.values, unit='deg'); _i, _d, _ = _c.match_to_catalog_sky(_c, nthneighbor=2)
ISO_ALL = (_d.arcsec > 4) & (GA.Gmag.values > 15.5) & (GA.Gmag.values < 19.5)
_mm = (GA.Gmag > 15.5) & (GA.Gmag < 19.5); ISO = ISO_ALL[_mm.values]; GA = GA[_mm].reset_index(drop=True)
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry, ApertureStats
def calib(im, ref):
    """median ref/im flux ratio of Gaia stars (G 15.5-19.5), r=3" aperture, local annulus."""
    gx, gy = W.all_world2pix(GA.RA_ICRS.values, GA.DE_ICRS.values, 0)
    k = (gx > 40) & (gx < im.shape[1] - 40) & (gy > 40) & (gy < im.shape[0] - 40)
    pos = np.c_[gx[k], gy[k]]
    def apf(x):
        ap = CircularAperture(pos, 11.5); an = CircularAnnulus(pos, 18, 26)
        bad = ApertureStats(~np.isfinite(x) * 1.0, ap).sum > 0
        f = aperture_photometry(np.nan_to_num(x), ap)['aperture_sum'].data - ApertureStats(x, an).median * ap.area
        f[bad] = np.nan; return f
    fs_, fr_ = apf(im), apf(ref)
    ok = (fs_ > 0) & (fr_ > 0) & np.isfinite(fs_) & np.isfinite(fr_)
    _, sc, ssd = sigma_clipped_stats(fr_[ok] / fs_[ok], sigma=2.5)
    return float(sc), int(ok.sum()), pos[ISO[k]]
def file2grid(f):
    return 'ogrid/' + (f.split('.')[0] + ('_' + f.split('[')[1][:-1] if '[' in f else '')) + '.fits'
def stack(sel, ref):
    cube, sig, scs = [], [], []
    for _, r in sel.iterrows():
        im = fits.getdata(file2grid(r.file)).astype(float)
        sc, n, _ = calib(im, ref)
        if n < 5 or not np.isfinite(sc): print('  skip (calib)', r.file, n); continue
        cube.append(im * sc); sig.append(r.sky_sigma_e * sc); scs.append(sc)
    cube = np.array(cube); sig = np.array(sig)
    wt = (1 / sig ** 2)[:, None, None]
    ok = np.isfinite(cube)
    if len(cube) >= 3:
        med = np.nanmedian(cube, 0); ok &= ~(np.abs(cube - med) > 5 * sig[:, None, None])
    m = np.nansum(np.nan_to_num(cube) * wt * ok, 0) / np.sum(wt * ok, 0)
    m[np.sum(ok, 0) == 0] = np.nan
    print('  scales e->nmgy', np.round(scs, 6).tolist())
    return m, len(cube)
rows = []
for (inst, night, filt), sel in fr[fr.good].groupby(['inst', 'night', 'filter']):
    b = REFB[filt]
    if b not in refs: refs[b] = lsref(b)
    ref = refs[b]; sci, nused = stack(sel, ref)
    region = (slice(int(Y0) - 300, int(Y0) + 300), slice(int(X0) - 300, int(X0) + 300))
    mask = np.zeros(sci.shape, bool); mask[int(Y0) - 8:int(Y0) + 9, int(X0) - 8:int(X0) + 9] = True
    mask |= ~np.isfinite(ref) | ~np.isfinite(sci)
    sci_cut = np.where(np.isfinite(sci), sci, np.nan)
    sc_st, nchk, isoxy = calib(sci_cut, ref); sci_cut = sci_cut * sc_st   # tie photometric scale to Gaia-star aperture ratio
    try:
        diff, broad, info = dp.subtract(sci_cut, ref, region, mask, kr=10, xy=isoxy, normalize=True)
        info['n_frames_used'] = nused; info['n_calib_stars'] = nchk; info['stack_rescale'] = sc_st
    except Exception as ex:
        print('FAIL', inst, night, filt, repr(ex)); continue
    xy, _ = dp.star_list(np.nan_to_num(broad), nsig=30, nmax=40)
    psf, nps = dp.build_psf(np.nan_to_num(broad), xy, r=14)
    f = dp.forced(diff, psf, X0, Y0); sig, med, n = dp.empirical_sigma(diff, psf, X0, Y0, 12, 250)
    m3 = 22.5 - 2.5 * np.log10(3 * sig); m5 = 22.5 - 2.5 * np.log10(5 * sig)
    band = {'gr': 'V'}.get(b, b); Ab = A[{'b': 'B', 'v': 'V'}.get(filt, band)] * EBV
    tag = f'{inst}_{night}_{filt}'
    fits.writeto(f'ogrid/DIFF_{tag}.fits', diff.astype(np.float32), W.to_header(), overwrite=True)
    fits.writeto(f'ogrid/STACK_{tag}.fits', sci.astype(np.float32), W.to_header(), overwrite=True)
    r = dict(instrument=inst, night=night, filter=filt, ref_band=b, n_frames=len(sel), exptime_total=float(sel.exptime.sum()),
             flux_diff_nmgy=f, sigma_emp_nmgy=sig, snr=f / sig, median_random=med, n_psf=nps,
             mag5_AB=m5, mag3_AB=m3, mag3_Vega_approx=m3 - ABVEGA[b], M3_abs=m3 - ABVEGA[b] - MU - Ab, A_band=Ab, **info)
    # outburst limit: brightest allowed source = max(flux, 0) + 3 sigma
    r['M_outburst_limit'] = 22.5 - 2.5 * np.log10(max(f, 0) + 3 * sig) - ABVEGA[b] - MU - Ab
    print(json.dumps(r, default=float), flush=True); rows.append(r)
pd.DataFrame(rows).to_csv('optical_results.csv', index=False)
