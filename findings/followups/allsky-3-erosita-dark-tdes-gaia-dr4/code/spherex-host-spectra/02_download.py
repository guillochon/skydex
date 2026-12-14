"""Download IRSA SPHEREx L2 cutouts around each host and slim them (keep 3x3 ePSF zones near the target)."""
import sys, os, warnings
warnings.filterwarnings('ignore')

import io, time, numpy as np, requests, psutil
from concurrent.futures import ThreadPoolExecutor, as_completed
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from astropy import log as _alog; _alog.setLevel('ERROR')
import os
from pathlib import Path
BASE = Path(__file__).resolve().parent                      # committed inputs/outputs live here
WORK = Path(os.environ.get('SPHEREX_WORK', BASE / 'work'))  # downloaded cutouts (~260 MB, not committed)
sys.path.insert(0, str(BASE)); from targets import TARGETS
psutil.Process().nice(getattr(psutil, 'BELOW_NORMAL_PRIORITY_CLASS', 10))  # run at low priority
SIZE = 0.03  # deg, ~17.5 SPHEREx pixels
sess = requests.Session()

def slim(raw, ra, dec):
    h = fits.open(io.BytesIO(raw))
    hd = h['IMAGE'].header
    w = WCS(hd)
    x, y = w.all_world2pix(ra, dec, 0)
    xa, ya = x + 1 - hd['CRPIX1A'], y + 1 - hd['CRPIX2A']  # 0-based active detector pixel coords
    e = h['EPSF'].data
    bx = int(np.clip(np.floor(xa / e['XWIDTH'][0]), 0, 20)); by = int(np.clip(np.floor(ya / e['YWIDTH'][0]), 0, 20))
    keep = (np.abs(e['BINX'] - bx) <= 1) & (np.abs(e['BINY'] - by) <= 1)
    ep = fits.BinTableHDU(e[keep], header=h['EPSF'].header, name='EPSF')
    out = fits.HDUList([h[0], h['IMAGE'], h['FLAGS'], h['VARIANCE'], h['ZODI'], ep, h['WCS-WAVE']])
    return out

def fetch(k, t, row, outdir):
    path = row['uri'].replace('ibe/data/', '')
    fn = os.path.join(outdir, os.path.basename(path).replace('.fits', '_cut.fits'))
    if os.path.exists(fn): return 'skip'
    url = 'https://irsa.ipac.caltech.edu/ibe/cutout'
    for attempt in range(5):
        try:
            r = sess.get(url, params=dict(ra=t['ra'], dec=t['dec'], size=SIZE, path=path), timeout=180)
            r.raise_for_status()
            slim(r.content, t['ra'], t['dec']).writeto(fn + '.tmp', overwrite=True)
            os.replace(fn + '.tmp', fn)
            return 'ok'
        except Exception as ex:
            err = ex; time.sleep(5 * (attempt + 1))
    return f'FAIL {path} {err}'

for k, t in TARGETS.items():
    outdir = f'{WORK}/cutouts/{k}'; os.makedirs(outdir, exist_ok=True)
    fr = Table.read(f'{BASE}/frames_{k}.csv')
    n = 0
    with ThreadPoolExecutor(8) as ex:
        futs = [ex.submit(fetch, k, t, row, outdir) for row in fr]
        for f in as_completed(futs):
            res = f.result(); n += 1
            if res.startswith('FAIL'): print(k, res, flush=True)
            if n % 100 == 0: print(k, n, '/', len(fr), flush=True)
    print(k, 'done', len(os.listdir(outdir)), flush=True)
