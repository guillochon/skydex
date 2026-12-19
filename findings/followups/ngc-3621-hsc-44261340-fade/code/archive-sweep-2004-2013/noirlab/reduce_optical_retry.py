"""Re-solve frames whose blind plate solution failed, using the solved WCS of a good frame of the same
pointing (same night & OBJECT) as the starting guess, then a shift search + staged Gaia refit."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reduce_optical as R
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
fr = pd.read_csv('frames_optical.csv'); fr['night'] = fr.date.str[:10]
bad = fr[(fr.nmatch < 15) | fr.astrom_rms.isna()]
def detect(img, fwhm=4.0):
    _, _, sd = sigma_clipped_stats(img[np.isfinite(img)])
    s = R.DAOStarFinder(fwhm=fwhm, threshold=6 * sd)(np.where(np.isfinite(img), img, np.nanmedian(img)) - np.nanmedian(img))
    s = s[np.argsort(-np.array(s['flux']))][:200]; return np.c_[np.array(s['xcentroid']), np.array(s['ycentroid'])]
cache = {}
for _, b in bad.iterrows():
    good = fr[(fr.night == b.night) & (fr.object == b.object) & (fr.nmatch >= 20)].sort_values('nmatch', ascending=False)
    if not len(good): print('no template for', b.file); continue
    gfile = good.iloc[0].file
    if b.inst == 'ct09m':
        if gfile not in cache:
            img, p, _ = R.ccd09('data/' + gfile); xy = detect(img)
            w, nm, rms = R.refine(xy, R.solve_blind(img, good.iloc[0].ra_cen, good.iloc[0].dec_cen, 0.396, R.gaia_wide(R.RA, R.DEC, 14), search_pix=800)[0][0], R.gaia_wide(R.RA, R.DEC, 14))
            cache[gfile] = w; print('template', gfile, nm, rms)
        img, p, _ = R.ccd09('data/' + b.file); xy = detect(img)
        w, nm, rms = R.shift_refine(xy, cache[gfile], R.gaia_wide(R.RA, R.DEC, 14), search_pix=700, binpix=8)
        meta = dict(file=b.file, inst='ct09m', date=b.date, filter=b['filter'], exptime=b.exptime, object=b.object, nmatch=nm, astrom_rms=rms, retry_template=gfile)
        cen = w.pixel_to_world(img.shape[1] / 2, img.shape[0] / 2); meta.update(ra_cen=cen.ra.deg, dec_cen=cen.dec.deg)
        R.finish(b.file.split('.')[0], img, w, meta)
    else:
        fn, ext = b.file.split('[')[0], 'im4'
        if gfile not in cache:
            # rebuild template WCS from the good Mosaic frame
            h = fits.open('data/' + gfile.split('[')[0]); e = h[ext]; p = e.header
            ys, xs = R.sec(p['DATASEC']); bxs = R.sec(p['BIASSEC'])[1]; raw = e.data.astype(float)
            im = np.full(raw.shape, np.nan); im[ys, xs] = raw[ys, xs] - np.median(raw[:, bxs])
            cache[gfile] = R.shift_refine(detect(im, 5.0), R.tan_wcs(p), R.gaia_wide(R.RA, R.DEC, 14), search_pix=1200, binpix=30)[0]
        h = fits.open('data/' + fn); e = h[ext]; p = e.header
        ys, xs = R.sec(p['DATASEC']); bxs = R.sec(p['BIASSEC'])[1]; raw = e.data.astype(float)
        ov = np.median(raw[:, bxs][:, 3:-3], axis=1)[:, None]
        img = np.full(raw.shape, np.nan); img[ys, xs] = (raw[ys, xs] - ov[ys]) * p['GAIN']
        w, nm, rms = R.shift_refine(detect(img, 5.0), cache[gfile], R.gaia_wide(R.RA, R.DEC, 14), search_pix=300, binpix=8)
        meta = dict(file=b.file, inst='mosaic_2', date=b.date, filter='R_Harris', exptime=b.exptime, object=b.object, nmatch=nm, astrom_rms=rms, ext=ext, retry_template=gfile)
        R.finish(fn.split('.')[0] + '_' + ext, img, w, meta)
new = pd.DataFrame(R.rows)
fr = fr[~fr.file.isin(new.file)].drop(columns='night')
pd.concat([fr, new]).to_csv('frames_optical.csv', index=False)
