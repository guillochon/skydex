"""Collect coverage + photometry into noirlab_results.json."""
import json, pandas as pd, numpy as np
MU = 29.11
opt = pd.read_csv('optical_results.csv'); nf = json.load(open('newfirm_results.json'))
fo = pd.read_csv('frames_optical.csv'); fn = pd.read_csv('frames_newfirm.csv')
expect = dict(b=None, v=25.88, r=24.2, R_Harris=24.2, i=23.16)   # expected AB of the pre-fade star (F555W, R~24.0 Vega -> ~24.2 AB, F814W)
out = dict(target=dict(name='HSC 44261340', ra=169.553735, dec=-32.828286, mu=MU, ebv=0.071),
  method=('Raw frames overscan-subtracted (no flats), plate-solved on Gaia DR3, resampled to the LS DR10 0.262"/px grid, '
          'calibrated frame-by-frame to the LS DR10 coadd via Gaia-star aperture ratios, stacked per night/filter, PSF-matched '
          '(delta-basis kernel, normalised to the Gaia photometric scale) and subtracted from LS DR10 (2014-2019 DECam). '
          'Forced PSF photometry at the target; sigma = robust scatter of the same measurement at ~600 random positions 3-65" from the target.'),
  optical=[], newfirm=nf, coverage_notes={})
for _, r in opt.iterrows():
    e = expect.get(r['filter']); d = r.to_dict()
    d['expected_prefade_AB'] = e
    d['verdict'] = 'not deep enough' if (e is None or r.mag3_AB < e) else 'check'
    out['optical'].append(d)
out['coverage_notes'] = {
 'ct4m newfirm 2011-04-13..15 (2011A-0139, PI Calzetti)': '24 Ks x60s + 48 Brg(2168) x200s instcal; target on array in all; reduced here against 2024 KXs stacks (2024A-937812) - see newfirm block; superseded by existing Skydex analysis.',
 'ct4m newfirm 2024-2026': '2024 KXs/HX/JX stacks public (SN 2024ggi programme, star 2 arcmin from SN); 2025B-460725 and 2026A-165518 proprietary until 2027-05..11.',
 'ct4m mosaic_2 2009-05-26': '3 "test" frames R Harris 10/120/30 s (PI not recorded, observers nvdbliek/sheathcote). Target on im4 (CCD NOAO 21 right amp), ~120 px from chip edge. Only the 120 s frame plate-solved; 10 s and 30 s frames failed astrometry (too few stars) and add <15% depth. Seeing ~3.4" (possibly a focus/test sequence).',
 'ct09m ccd_imager 2007-04-21 & 2008-05-02 (smarts, Spekkens programme)': 'two-tile BVRI mosaic of NGC 3621 (tiles "NGC 3621_1/_2"); target covered by both tiles (header RA wrong on B frames; plate solutions used). Many tile-1 2007 frames cloudy (transmission down to ~5-50%), down-weighted.',
 'ct09m ccd_imager 2012-06-15/16': '3+3 x60 s R frames (observers "girls", Barker&Anderson), target near frame centre.',
 'ct09m ccd_imager other in-window': '2009-04-24 (49\'), 2010-02-19 (76\'), 2010-07-18 (13\', 1 s), 2012-03-10 (18\') pointings: target off the 13.5\' field. 2013-04-05 onward also off-field except 2017-03-20..24 (Boquien, griz 36x420 s, 1\' from target: post-window, not reduced; DECam/LS is deeper).',
 'ct13m andicam 2008-2016 (133 frames)': 'none cover: pointings 26-78\' away (focus fields "focus", w1116-32, NGC 3783); ANDICAM optical FOV 6\', IR 2.4\'.',
 'ct1m y4kcam 2008-02-12, 2011-07-02': 'none cover: HD098220 standard (44\') and LHS 2400 (72\'); FOV 20\'.',
 'ct4m ccd_spec 2010-02-24 (2010A-0473, Lepine)': 'long-slit spectra of PM_I11227-3205, 72\' away: star not in slit.',
 'ct4m ispi 2008-10-11': '1 test frame 61\' away (Burgasser programme): no.',
 'soar osiris 2009-07-05': 'lamp frames 72\' away: no.',
 'soar sami 2015-03-17': '122 tiny pointing-test frames (1-150 s, "NGC3621 opinting"), post-window; not useful.',
 'soar goodman 2018 / ghts / triplespec 2024-25 / ghts imager 2025-26': 'post-window spectra / SN 2024ggi follow-up; imager frames proprietary until 2027.',
 'ct4m decam 2014-2026': 'post-window; used via Legacy Survey DR10 coadd (g,r,i,z) as reference.',
}
json.dump(out, open('noirlab_results.json', 'w'), indent=1, default=lambda x: None if (isinstance(x, float) and np.isnan(x)) else float(x))
print('ok')
