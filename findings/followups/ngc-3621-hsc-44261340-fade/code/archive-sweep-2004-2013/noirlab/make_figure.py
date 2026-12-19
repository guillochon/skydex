"""Figure: 30"x30" cutouts around HSC 44261340 for the in-window NOIRLab epochs:
CTIO 0.9m I 2007-04-21, Mosaic-2 R 2009-05-26 (vs Legacy Survey DR10), NEWFIRM Ks+2.17um 2011-04 (vs NEWFIRM KXs 2024).
Columns: epoch stack, reference, PSF-matched difference (epoch - reference). N up, E left."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, json, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.visualization import ZScaleInterval
RA, DEC = 169.553735, -32.828286
def cut(fn, half_arcsec=15):
    h = fits.open(fn)[0]; w = WCS(h.header); x, y = [float(v) for v in w.all_world2pix(RA, DEC, 0)]
    from astropy.wcs.utils import proj_plane_pixel_scales
    ps = float(proj_plane_pixel_scales(w)[0]) * 3600; n = int(half_arcsec / ps)
    return h.data[int(round(y)) - n:int(round(y)) + n + 1, int(round(x)) - n:int(round(x)) + n + 1], ps
opt = pd.read_csv('optical_results.csv')
mo = opt[opt.instrument == 'mosaic_2'].iloc[0]
ci = opt[(opt.night == '2007-04-21') & (opt['filter'] == 'i')].iloc[0]
nf = json.load(open('newfirm_results.json')); nr = [r for r in nf['results'] if r['label'] == '2011_all_Ks+2168'][0]
rows = [
 ('CTIO 0.9m I 2007-04-21 (20x180 s)', 'ogrid/STACK_ct09m_2007-04-21_i.fits', 'lsdr10/ls_dr10_i.fits', 'LS DR10 i (DECam 2014-19)', 'ogrid/DIFF_ct09m_2007-04-21_i.fits',
  f"2007 - LS: {ci.flux_diff_nmgy:+.2f}±{ci.sigma_emp_nmgy:.2f} nmgy; 3σ i>{ci.mag3_AB:.2f} AB (star ~23.2)"),
 ('Mosaic-2 R 2009-05-26 (120 s, seeing ~3.4")', 'ogrid/STACK_mosaic_2_2009-05-26_R_Harris.fits', 'lsdr10/ls_dr10_r.fits', 'LS DR10 r (DECam 2014-19)', 'ogrid/DIFF_mosaic_2_2009-05-26_R_Harris.fits',
  f"2009 - LS: {mo.flux_diff_nmgy:+.2f}±{mo.sigma_emp_nmgy:.2f} nmgy; 3σ r>{mo.mag3_AB:.2f} AB (star ~24.2)"),
 ('NEWFIRM Ks+2.17µm 2011-04-13..15 (stack)', 'grid/STACK_2011_all_Ks+2168.fits', 'grid/STACK_2024_KXs.fits', 'NEWFIRM KXs 2024', 'grid/DIFF_2011_all_Ks+2168.fits',
  f"2011 - 2024: {nr['flux_diff_zp25']:+.0f}±{nr['sigma_emp']:.0f} (Ks 19.67 = {nr['flux_expected_Ks19.67']:.0f}); 3σ Ks>{nr['mag_3sigma_limit_Ks']:.2f}"),
]
fig, ax = plt.subplots(3, 3, figsize=(12, 12.4))
for i, (t1, f1, f2, t2, f3, t3) in enumerate(rows):
    for j, (f, t) in enumerate([(f1, t1), (f2, t2), (f3, t3)]):
        d, ps = cut(f); a = ax[i, j]
        v = ZScaleInterval().get_limits(d[np.isfinite(d)])
        n = d.shape[0] // 2
        a.imshow(d, origin='lower', cmap='gray_r', vmin=v[0], vmax=v[1], extent=[n * ps, -n * ps, -n * ps, n * ps])
        a.add_patch(plt.Circle((0, 0), 1.5, fill=False, color='r', lw=1.2)); a.set_title(t, fontsize=8.5)
        a.set_xlabel('ΔRA (″, E left)', fontsize=8); a.tick_params(labelsize=7)
fig.suptitle('HSC 44261340 (NGC 3621): NOIRLab archive epochs inside 2004.4–2013.0, PSF-matched differences', fontsize=10)
plt.tight_layout(); plt.savefig('noirlab_fig_epochs_2007_2009_2011.png', dpi=130)
