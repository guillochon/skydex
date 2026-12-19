"""Stack the registered NEWFIRM frames (ZP=25 Vega Ks, 2MASS-calibrated), PSF-match and subtract the 2011 epoch
against the 2024 KXs reference, and measure forced PSF flux at HSC 44261340 with empirical noise."""
import numpy as np, pandas as pd, json, psutil, os, sys
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits
from astropy.wcs import WCS
from nf_common import RA, DEC
import diffphot as dp
MU, EBV = 29.11, 0.071; A_K = 0.306 * EBV * 3.1 * 0.117 / 0.117 if False else 0.0 + 0.302 * EBV * 3.1 / 3.1 * 0.0  # placeholder
A_KS = 0.0245 * 3.1 * EBV / 0.0245 * 0.0 + 0.36 * EBV   # Ks extinction, A_Ks/E(B-V)=0.36 (Schlafly & Finkbeiner 2011, 2MASS Ks)
fr = pd.read_csv('frames_newfirm.csv'); fr['night'] = fr.dateobs.str[:10]
fr['good'] = (fr.nmatch >= 20) & (fr.astrom_rms < 0.3) & (fr.zp_sig < 0.2)
H = fits.getheader('grid/' + fr.file[0].split('.')[0] + '.fits'); W = WCS(H)
X0, Y0 = [float(v) for v in W.all_world2pix(RA, DEC, 0)]
def stack(sel):
    num = 0; den = 0; cube = []
    for _, r in sel.iterrows():
        im = fits.getdata('grid/' + r.file.split('.')[0] + '.fits').astype(float)
        wt = 1 / r.sky_sigma_zp25 ** 2; cube.append(im)
        ok = np.isfinite(im); num = num + np.where(ok, im * wt, 0); den = den + np.where(ok, wt, 0)
    m = num / den
    if len(cube) >= 5:   # clip outliers (cosmics / hot pixels) at 5 sigma against the weighted mean
        cube = np.array(cube); sig = np.array([1 / np.sqrt(1 / s ** 2) for s in sel.sky_sigma_zp25])[:, None, None]
        bad = np.abs(cube - m) > 5 * sig
        wts = (1 / sel.sky_sigma_zp25.values ** 2)[:, None, None] * (np.isfinite(cube) & ~bad)
        m = np.nansum(np.nan_to_num(cube) * wts, 0) / wts.sum(0)
    m[den == 0] = np.nan
    return m, float(1 / np.sqrt(sum(1 / sel.sky_sigma_zp25 ** 2)))
def measure(sci, ref, label, kr=6):
    region = (slice(int(Y0) - 260, int(Y0) + 260), slice(int(X0) - 260, int(X0) + 260))
    mask = np.zeros(sci.shape, bool); mask[int(Y0) - 6:int(Y0) + 7, int(X0) - 6:int(X0) + 7] = True
    mask |= ~np.isfinite(ref) | ~np.isfinite(sci)
    diff, broad, info = dp.subtract(sci, ref, region, mask, kr=kr)
    xy, _ = dp.star_list(broad, nsig=30, nmax=40)
    psf, nps = dp.build_psf(broad, xy, r=9)
    f = dp.forced(diff, psf, X0, Y0)
    sig, med, n = dp.empirical_sigma(diff, psf, X0, Y0, 8, 150)
    fsci = dp.forced(np.nan_to_num(broad), psf, X0, Y0)
    res = dict(label=label, flux_diff_zp25=f, sigma_emp=sig, median_random=med, n_random=n, n_psf_stars=nps, **info)
    res['snr'] = f / sig
    res['mag_3sigma_limit_Ks'] = 25 - 2.5 * np.log10(3 * sig)
    res['mag_5sigma_limit_Ks'] = 25 - 2.5 * np.log10(5 * sig)
    res['mag_diff_if_positive'] = 25 - 2.5 * np.log10(f) if f > 0 else None
    res['Mabs_3sigma_limit'] = res['mag_3sigma_limit_Ks'] - MU - A_KS
    # expected flux of Ks=19.67 (2004) and 18.3 (2000)
    res['flux_expected_Ks19.67'] = 10 ** (-0.4 * (19.67 - 25)); res['flux_expected_Ks18.3'] = 10 ** (-0.4 * (18.3 - 25))
    res['snr_if_Ks19.67'] = res['flux_expected_Ks19.67'] / sig
    print(json.dumps(res, default=float), flush=True)
    return res, diff, broad, psf
if __name__ == '__main__':
    g = fr[fr.good]
    print('excluded frames:', fr[~fr.good].file.tolist())
    sets = {
        '2011_all_Ks+2168': g[g.dateobs < '2012'],
        '2011_Ks': g[(g.dateobs < '2012') & (g['filter'].astype(str) == 'Ks')],
        '2011_2168': g[(g.dateobs < '2012') & (g['filter'].astype(str) == '2168')],
        '2011-04-14': g[g.night == '2011-04-14'], '2011-04-15': g[g.night == '2011-04-15'], '2011-04-16': g[g.night == '2011-04-16'],
    }
    ref, sref = stack(g[g['filter'].astype(str) == 'KXs']); fits.writeto('grid/STACK_2024_KXs.fits', ref.astype(np.float32), H, overwrite=True)
    out = dict(target=dict(ra=RA, dec=DEC, x=X0, y=Y0), ref_sigma_pix=sref, A_Ks=A_KS, results=[])
    for k, sel in sets.items():
        sci, ss = stack(sel); fits.writeto(f'grid/STACK_{k}.fits', sci.astype(np.float32), H, overwrite=True)
        r, diff, broad, psf = measure(sci, ref, k)
        r.update(n_frames=len(sel), exptime_total=float(sel.exptime.sum()), sci_sigma_pix=ss, dates=f'{sel.dateobs.min()[:10]}..{sel.dateobs.max()[:10]}')
        out['results'].append(r)
        fits.writeto(f'grid/DIFF_{k}.fits', diff.astype(np.float32), H, overwrite=True)
        if k == '2011_all_Ks+2168': fits.writeto('grid/PSF_2011_all.fits', psf.astype(np.float32), overwrite=True)
    # sanity: reference against itself split (2024-05-25 vs 2024-06-18) -> should be ~0 at the target
    a = g[(g['filter'].astype(str) == 'KXs') & (g.night == '2024-05-25')]; b = g[(g['filter'].astype(str) == 'KXs') & (g.night == '2024-06-18')]
    sa, _ = stack(a); sb, _ = stack(b); r, *_ = measure(sa, sb, '2024-05-25_vs_2024-06-18_null'); out['results'].append(r)
    json.dump(out, open('newfirm_results.json', 'w'), indent=1, default=float)
