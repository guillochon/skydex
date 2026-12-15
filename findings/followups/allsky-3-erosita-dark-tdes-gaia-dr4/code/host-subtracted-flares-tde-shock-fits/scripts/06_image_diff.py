"""Independent PSF-matched difference photometry of the CFHT/MegaPrime and DECam cutouts (parent repo).

For each (flare epoch, quiescent reference) pair:
  1. Background-subtract both images (sep), measure stellar FWHM from catalogued stars.
  2. Convolve the sharper image with a Gaussian so both share the broader PSF.
  3. Find the photometric scale k (reference / epoch) from the median flux ratio of common stars.
  4. Aperture-sum at the host nucleus (Gaia DR4 position) in both, D = k*F_epoch - F_ref (counts).
  5. Calibrate D with the reference image's aperture zeropoint, fitted to catalogue stars measured in the same
     aperture (this also applies the aperture correction for a point source).
  6. Errors = blank-sky aperture scatter in the difference image (+) scale error x host aperture flux (+)
     PSF-mismatch floor = robust scatter of (k F_e - F_r)/F_r for bright stars x host aperture flux.
Null pairs (two quiescent epochs) are run the same way as a check.
Catalogues: SDSS DR18 stars (J161001, CFHT u/r/gri), Gaia DR4 synthetic SDSS-system photometry (DECam fields).
"""
import sys, os, json, warnings
warnings.filterwarnings('ignore')
import numpy as np, requests, sep, pyvo
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.convolution import Gaussian2DKernel, convolve_fft
from astropy import log as _alog; _alog.setLevel('ERROR')
sys.path.insert(0, 'scripts'); from targets import TARGETS

import os
D = os.environ.get('TRIAD_DATA', 'triad-repo/data/')   # data/ of github.com/Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4
# pairs: (target, band label, MOSFiT band/instrument, epoch file, reference file, kind)
PAIRS = [
    ('J161001', 'u', 'MegaCam.u', 'j161001_cfht_u_20170725_PEAK.fits', 'j161001_cfht_u_20180515_post.fits', 'flare'),
    ('J161001', 'u', 'MegaCam.u', 'j161001_cfht_u_20170725_PEAK.fits', 'j161001_cfht_u_20180424_post.fits', 'flare'),
    ('J161001', 'u', 'MegaCam.u', 'j161001_cfht_u_20180424_post.fits', 'j161001_cfht_u_20180515_post.fits', 'null'),
    ('J161001', 'gri', 'MegaCam.gri', 'j161001_cfht_gri_20170820a_PEAK.fits', 'j161001_cfht_gri_20170526_pre.fits', 'flare'),
    ('J161001', 'gri', 'MegaCam.gri', 'j161001_cfht_gri_20170820c_PEAK.fits', 'j161001_cfht_gri_20170526_pre.fits', 'flare'),
    ('J161001', 'gri', 'MegaCam.gri', 'j161001_cfht_gri_20170820c_PEAK.fits', 'j161001_cfht_gri_20170820a_PEAK.fits', 'null'),
    ('J161001', 'r', 'MegaCam.r', 'j161001_cfht_r_20170620_RISE.fits', 'j161001_cfht_r_20170420_pre.fits', 'flare'),
    ('J161001', 'r', 'MegaCam.r', 'j161001_cfht_r_20170620_RISE.fits', 'j161001_cfht_r_20200616_post.fits', 'flare'),
    ('J161001', 'r', 'MegaCam.r', 'j161001_cfht_r_20200616_post.fits', 'j161001_cfht_r_20170420_pre.fits', 'null'),
    ('J064449', 'g', 'DECam.g', 'j064449_decam_g_2019a.fits', 'j064449_decam_g_2016a.fits', 'flare'),
    ('J064449', 'g', 'DECam.g', 'j064449_decam_g_2019b.fits', 'j064449_decam_g_2016b.fits', 'flare'),
    ('J064449', 'g', 'DECam.g', 'j064449_decam_g_2016b.fits', 'j064449_decam_g_2016a.fits', 'null'),
    ('J064449', 'r', 'DECam.r', 'j064449_decam_r_2019a.fits', 'j064449_decam_r_2016a.fits', 'flare'),
    ('J064449', 'r', 'DECam.r', 'j064449_decam_r_2019a.fits', 'j064449_decam_r_2016b.fits', 'flare'),
    ('J064449', 'r', 'DECam.r', 'j064449_decam_r_2018Jan.fits', 'j064449_decam_r_2016a.fits', 'null'),
    ('J064449', 'z', 'DECam.z', 'j064449_decam_z_2018Oct.fits', 'j064449_decam_z_2019Feb.fits', 'flare-minus-flare'),
    ('J145622', 'g', 'DECam.g', 'j145622_decam_g_201906_rise.fits', 'j145622_decam_g_201704_base.fits', 'flare'),
    ('J145622', 'g', 'DECam.g', 'j145622_decam_g_201906_rise.fits', 'j145622_decam_g_201902_null.fits', 'flare'),
    ('J145622', 'g', 'DECam.g', 'j145622_decam_g_201902_null.fits', 'j145622_decam_g_201704_base.fits', 'null'),
    ('J145622', 'i', 'DECam.i', 'j145622_decam_i_202002_null.fits', 'j145622_decam_i_202105_base.fits', 'null'),
]
APFS = (1.0, 1.5, 2.0, 3.0, 4.0, 5.0)
DET_SIG, MIN_PAIRS = 8, 5   # source detection threshold and minimum common sources for registration/scaling
CATBAND = {'u': ('u', 'g'), 'gri': ('r', 'g', 'i'), 'r': ('r', 'g', 'i'), 'g': ('g', 'g', 'r'), 'i': ('i', 'r', 'i'), 'z': ('z', 'r', 'z')}

_cat_cache = {}
def catalogue(k):
    """Stars with SDSS-system mags near target: SDSS DR18 (north) or Gaia DR4 synthetic (south)."""
    if k in _cat_cache: return _cat_cache[k]
    fn = f'data/calstars_{k}.ecsv'
    if os.path.exists(fn):
        _cat_cache[k] = Table.read(fn); return _cat_cache[k]
    t = TARGETS[k]
    if t['dec'] > 0:
        r = 4.0 / 60
        q = (f"SELECT ra, dec, psfMag_u AS u, psfMag_g AS g, psfMag_r AS r, psfMag_i AS i, psfMag_z AS z, "
             f"psfMagErr_u AS eu, psfMagErr_r AS er FROM Star WHERE ra BETWEEN {t['ra']-r/np.cos(np.radians(t['dec'])):.5f} "
             f"AND {t['ra']+r/np.cos(np.radians(t['dec'])):.5f} AND dec BETWEEN {t['dec']-r:.5f} AND {t['dec']+r:.5f} "
             f"AND clean = 1 AND psfMag_r BETWEEN 14.5 AND 21.5")
        js = requests.get('https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch', params=dict(format='json', cmd=q), timeout=120).json()
        c = Table(rows=[tuple(r.values()) for r in js[0]['Rows']], names=list(js[0]['Rows'][0].keys()))
        c.meta['source'] = 'SDSS DR18 Star (psfMag, clean)'
    else:
        g = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
        c = g.search(f"""SELECT s.ra, s.dec, p.u_sdss_mag AS u, p.g_sdss_mag AS g, p.r_sdss_mag AS r, p.i_sdss_mag AS i, p.z_sdss_mag AS z
            FROM gaiadr4.gaia_source AS s JOIN gaiadr4.synthetic_photometry_gspc AS p USING (source_id)
            WHERE CONTAINS(POINT('ICRS', s.ra, s.dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, 0.07)) = 1""").to_table()
        c.meta['source'] = 'Gaia DR4 synthetic_photometry_gspc (SDSS system)'
    c.write(fn, overwrite=True); _cat_cache[k] = c
    return c

def load(fn):
    h = fits.open(fn if os.sep in fn or '/' in fn else D + fn)[0]
    img = h.data.astype(np.float64).copy(order='C'); hd = h.header
    w = WCS(hd)
    bkg = sep.Background(img, bw=64, bh=64)
    return img - bkg.back(), bkg.globalrms, w, hd

def star_positions(img, rms, w, cat):
    """Detected sources matched to catalogue stars; returns pixel x, y and catalogue rows."""
    obj = sep.extract(img, 5, err=rms, minarea=8)
    ok = (obj['flag'] == 0)
    obj = obj[ok]
    cx, cy = w.all_world2pix(np.array(cat['ra'], float), np.array(cat['dec'], float), 0)
    out = []
    for i, (x, y) in enumerate(zip(cx, cy)):
        if not (15 < x < img.shape[1] - 15 and 15 < y < img.shape[0] - 15): continue
        d = np.hypot(obj['x'] - x, obj['y'] - y)
        j = np.argmin(d) if len(d) else None
        if j is not None and d[j] < 4: out.append((obj['x'][j], obj['y'][j], i))
    return np.array(out)

def fwhm_of(img, xs, ys, compact=False):
    """FWHM (pix) from flux_radius (half-light radius ~ FWHM/2 for a Gaussian): median over catalogue stars,
    or the 20th percentile over all common sources (the most compact ones are stars) when compact=True."""
    r, flag = sep.flux_radius(img, xs, ys, 6.0 * np.ones_like(xs), 0.5, subpix=5)
    r = r[(flag == 0) & np.isfinite(r) & (r > 0.5)]
    return 2.0 * (np.percentile(r, 20) if compact else np.median(r))

def apsum(img, xs, ys, r, rin, rout):
    f, fe, flag = sep.sum_circle(img, xs, ys, r, bkgann=(rin, rout), subpix=5)
    return f

def run_pair(k, band, mband, f_epoch, f_ref, kind):
    t = TARGETS[k]; cat = catalogue(k)
    ie, rmse, we, he = load(f_epoch); ir, rmsr, wr, hr = load(f_ref)
    cb = CATBAND[band]
    good = np.isfinite(np.array(cat[cb[0]], float)) & (np.array(cat[cb[0]], float) < 21) & (np.array(cat[cb[0]], float) > 13)
    cat = cat[good]
    # catalogue stars in the reference (zeropoint) and in each image (FWHM)
    sr = star_positions(ir, rmsr, wr, cat); se = star_positions(ie, rmse, we, cat)
    # zeropoint from the reference if it has >= 3 catalogue stars, else from the epoch image (transferred via k)
    if len(sr) >= 3: zfrom, zs = 'ref', sr
    elif len(se) >= 3: zfrom, zs = 'epoch', se
    else: return dict(target=k, band=band, epoch=f_epoch, ref=f_ref, kind=kind, error='fewer than 3 catalogue stars in both images')
    zx, zy, zi = zs[:, 0], zs[:, 1], zs[:, 2].astype(int)
    # all clean detections common to both epochs (matched on sky, >10" from the host) set the photometric scale
    def dets(img, rms, w):
        o = sep.extract(img, DET_SIG, err=rms, minarea=10); o = o[(o['flag'] == 0)]
        ra, de = w.all_pix2world(o['x'], o['y'], 0); return o, ra, de
    oe, rae, dee = dets(ie, rmse, we); orr, rar, der = dets(ir, rmsr, wr)
    cosd = np.cos(np.radians(t['dec'])); pairs = []
    for j in range(len(orr)):
        d = 3600 * np.hypot((rae - rar[j]) * cosd, dee - der[j]); i = np.argmin(d) if len(d) else -1
        far = 3600 * np.hypot((rar[j] - t['ra']) * cosd, der[j] - t['dec']) > 10
        if i >= 0 and d[i] < 1.5 and far: pairs.append((oe['x'][i], oe['y'][i], orr['x'][j], orr['y'][j]))
    pairs = np.array(pairs)
    if len(pairs) < MIN_PAIRS: return dict(target=k, band=band, epoch=f_epoch, ref=f_ref, kind=kind, error=f'only {len(pairs)} common sources')
    xe, ye, xr, yr = pairs.T
    A = np.vstack([np.ones_like(xr), xr, yr]).T
    keep = np.ones(len(xr), bool)
    for _ in range(3):
        cx_, *_ = np.linalg.lstsq(A[keep], xe[keep], rcond=None); cy_, *_ = np.linalg.lstsq(A[keep], ye[keep], rcond=None)
        res_ = np.hypot(A @ cx_ - xe, A @ cy_ - ye); keep = res_ < max(3 * np.median(res_[keep]), 0.3)
    reg_rms = float(np.sqrt(np.mean(res_[keep] ** 2)))
    x0, y0 = wr.all_world2pix(t['ra'], t['dec'], 0)
    xtr, ytr = x0, y0
    for _ in range(5):   # windowed centroid of the nucleus in the reference
        xtr, ytr, _f = sep.winpos(ir, np.array([float(xtr)]), np.array([float(ytr)]), np.array([1.5])); xtr, ytr = float(xtr[0]), float(ytr[0])
    if np.hypot(xtr - x0, ytr - y0) > 3: xtr, ytr = float(x0), float(y0)
    xte = float(cx_ @ [1, xtr, ytr]); yte = float(cy_ @ [1, xtr, ytr])
    fw_e = fwhm_of(ie, se[:, 0], se[:, 1]) if len(se) >= 3 else fwhm_of(ie, xe, ye, compact=True)
    fw_r = fwhm_of(ir, sr[:, 0], sr[:, 1]) if len(sr) >= 3 else fwhm_of(ir, xr, yr, compact=True)
    # pixel scales may differ slightly; work in each image's own pixels but match FWHM in arcsec
    ps_e = np.sqrt(abs(np.linalg.det(we.pixel_scale_matrix))) * 3600; ps_r = np.sqrt(abs(np.linalg.det(wr.pixel_scale_matrix))) * 3600
    fwa_e, fwa_r = fw_e * ps_e, fw_r * ps_r
    fwa = max(fwa_e, fwa_r)
    if fwa_e < fwa_r:
        s = np.sqrt((fwa / ps_e) ** 2 - fw_e ** 2) / 2.3548; ie = np.ascontiguousarray(convolve_fft(ie, Gaussian2DKernel(s), boundary='wrap'))
    else:
        s = np.sqrt((fwa / ps_r) ** 2 - fw_r ** 2) / 2.3548; ir = np.ascontiguousarray(convolve_fft(ir, Gaussian2DKernel(s), boundary='wrap'))
    res = []
    for apf in APFS:   # aperture radius in units of matched FWHM
        ra_e, ra_r = apf * fwa / ps_e, apf * fwa / ps_r
        ann_e, ann_r = (4 * fwa / ps_e, 6 * fwa / ps_e), (4 * fwa / ps_r, 6 * fwa / ps_r)
        Fse = apsum(ie, xe, ye, ra_e, *ann_e); Fsr = apsum(ir, xr, yr, ra_r, *ann_r)
        okk = (Fse > 0) & (Fsr > 0)
        ratio = Fsr[okk] / Fse[okk]
        kscale = np.median(ratio); kerr = 1.4826 * np.median(np.abs(ratio - kscale)) / np.sqrt(okk.sum())
        # zeropoint (AB, SDSS-system) of reference image for this aperture, with colour term if enough stars
        Fz = apsum(ir, zx, zy, ra_r, *ann_r) if zfrom == 'ref' else apsum(ie, zx, zy, ra_e, *ann_e); okz = Fz > 0
        mcat = np.array(cat[cb[0]][zi], float)[okz]
        col = (np.array(cat[cb[1]][zi], float) - np.array(cat[cb[2]][zi], float))[okz] if len(cb) == 3 else (np.array(cat['u'][zi], float) - np.array(cat['g'][zi], float))[okz]
        minst = -2.5 * np.log10(Fz[okz])
        sel = np.isfinite(mcat) & np.isfinite(col) & (mcat < 20.5)
        if sel.sum() >= 8:
            A = np.vstack([np.ones(sel.sum()), col[sel]]).T
            coef, *_ = np.linalg.lstsq(A, mcat[sel] - minst[sel], rcond=None)
            for _ in range(3):
                r_ = mcat[sel] - minst[sel] - A @ coef; m2 = np.abs(r_ - np.median(r_)) < 3 * 1.4826 * np.median(np.abs(r_ - np.median(r_))) + 1e-3
                coef, *_ = np.linalg.lstsq(A[m2], (mcat[sel] - minst[sel])[m2], rcond=None)
            zp, cterm = coef; zscat = 1.4826 * np.median(np.abs(r_ - np.median(r_))); nzp = m2.sum()
        else:
            zp = np.median(mcat[sel] - minst[sel]); cterm = 0.0
            zscat = 1.4826 * np.median(np.abs(mcat[sel] - minst[sel] - zp)) + 0.03; nzp = sel.sum()
        if zfrom == 'epoch': zp = zp + 2.5 * np.log10(kscale)   # convert to reference-image counts
        # natural-system ZP: m_nat = m_cat - cterm*col  =>  m_nat = minst + zp (by construction of the fit)
        ujy = 10 ** (-0.4 * (zp - 23.9))
        Fe = apsum(ie, np.array([xte]), np.array([yte]), ra_e, *ann_e)[0]; Fr = apsum(ir, np.array([xtr]), np.array([ytr]), ra_r, *ann_r)[0]
        Dc = kscale * Fe - Fr
        # empirical noise: random blank apertures on both images (difference of independent positions is fine)
        rng = np.random.default_rng(1)
        def blank(img, rr, n=300):
            xs = rng.uniform(3 * rr, img.shape[1] - 3 * rr, n); ys = rng.uniform(3 * rr, img.shape[0] - 3 * rr, n)
            v = sep.sum_circle(img, xs, ys, rr, subpix=5)[0]
            return 1.4826 * np.median(np.abs(v - np.median(v)))
        noise = np.hypot(kscale * blank(ie, ra_e), blank(ir, ra_r))
        bright = okk & (Fsr > 50 * noise)
        frac = (kscale * Fse - Fsr)[bright] / Fsr[bright] if bright.sum() >= 3 else np.array([0.02])
        floor = 1.4826 * np.median(np.abs(frac - np.median(frac)))
        err_c = np.sqrt(noise ** 2 + (kerr * Fe) ** 2 + (floor * Fr) ** 2)
        res.append(dict(target=k, band=band, mosfit_band=mband, kind=kind, epoch=f_epoch, ref=f_ref,
                        mjd=he['MJD-OBS'], mjd_ref=hr['MJD-OBS'], fwhm_e_as=round(fwa_e, 2), fwhm_r_as=round(fwa_r, 2),
                        ap_fwhm=apf, zp_from=zfrom, reg_rms_pix=reg_rms, nuc_offset_pix=float(np.hypot(xtr - x0, ytr - y0)), nstars=int(okk.sum()), k=kscale, k_err=kerr, zp=zp, cterm=cterm, zp_scatter=zscat, nzp=int(nzp),
                        host_ap_ujy=Fr * ujy, diff_ujy=Dc * ujy, err_ujy=err_c * ujy, snr=Dc / err_c,
                        noise_ujy=noise * ujy, scale_err_ujy=kerr * Fe * ujy, psf_floor_frac=floor,
                        dmag=-2.5 * np.log10((Fr + Dc) / Fr)))
    # adopt r = 2 FWHM (robust to residual registration / PSF-core mismatch, not yet noise-dominated);
    # add the scatter of the 1.5-4 FWHM apertures as a systematic
    spread = np.std([x['diff_ujy'] for x in res if 1.5 <= x['ap_fwhm'] <= 4.0])
    for x in res:
        x['adopted'] = (x['ap_fwhm'] == 2.0); x['ap_sys_ujy'] = spread
        x['err_tot_ujy'] = float(np.hypot(x['err_ujy'], spread))
    return res

if __name__ == '__main__':
    rows = []
    for p in PAIRS:
        r = run_pair(*p)
        if isinstance(r, dict): print('FAILED', r); continue
        rows += r
        a = [x for x in r if x['adopted']][0]
        print(f"{a['target']} {a['band']:3s} {a['kind']:17s} {a['epoch'][8:-5]:>18s} - {a['ref'][8:-5]:<18s} FWHM {a['fwhm_e_as']}/{a['fwhm_r_as']}\" "
              f"N*={a['nstars']:2d} zp={a['zp']:.3f}(c={a['cterm']:+.2f},N={a['nzp']},s={a['zp_scatter']:.3f}) host={a['host_ap_ujy']:6.1f}uJy "
              f"diff={a['diff_ujy']:7.2f}+/-{a['err_tot_ujy']:5.2f} ({a['diff_ujy']/a['err_tot_ujy']:+6.1f}s) dmag={a['dmag']:+.3f} | ap={a['ap_fwhm']}FWHM zp_from={a['zp_from']} | all: {' '.join(f"{x['diff_ujy']:.1f}" for x in r)}")
    Table(rows).write('out/image_diff_phot.ecsv', overwrite=True)
