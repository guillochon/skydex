"""Extra DECam g reference for J064449 from the standalone Skydex post's repo
(Belzedar94/erass-j064449-gaia-dr4-decam-tde, data/decam_g_2018Jan_709288_N27.fits, sha256 694c07d4...86c3,
MJD 58122.2, 60 s). It has only 4-5 usable stars in common with the other epochs, so the registration/scale
use a 5-sigma detection threshold and >= 4 common sources (the main script needs 8 sigma and >= 5)."""
import importlib.util as u, sys
from astropy.table import Table
sys.path.insert(0, 'scripts')
s = u.spec_from_file_location('m', 'scripts/06_image_diff.py'); m = u.module_from_spec(s); s.loader.exec_module(m)
m.DET_SIG, m.MIN_PAIRS = 5, 4
import os
G18 = os.path.join(os.environ.get('STANDALONE_DATA', 'standalone-repo/data/'), 'decam_g_2018Jan_709288_N27.fits')   # github.com/Belzedar94/erass-j064449-gaia-dr4-decam-tde
rows = []
for ep, ref, kind in [('j064449_decam_g_2019a.fits', G18, 'flare'), ('j064449_decam_g_2019b.fits', G18, 'flare'),
                      (G18, 'j064449_decam_g_2016a.fits', 'null'), (G18, 'j064449_decam_g_2016b.fits', 'null')]:
    r = m.run_pair('J064449', 'g', 'DECam.g', ep, ref, kind)
    a = [x for x in r if x['adopted']][0]; rows.append(a)
    print(f"{kind:5s} {ep.split('/')[-1]:34s} - {ref.split('/')[-1]:34s} {a['diff_ujy']:6.2f} +/- {a['err_tot_ujy']:.2f} uJy")
Table(rows).write('out/image_diff_j064449_g2018jan.ecsv', overwrite=True)
