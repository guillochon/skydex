"""Attach a scan position angle to every Gaia DR4 transit, from gaiadr4.commanded_scan_law.

For extended hosts, Gaia's along-scan window samples a different part of the galaxy at each scan angle,
so the 'host' flux in each band depends on scan angle. We need psi per transit to model that baseline.
"""
import sys, warnings, numpy as np, pyvo
warnings.filterwarnings('ignore')
from astropy.io.votable import parse
from astropy.table import Table, vstack
sys.path.insert(0, 'scripts'); from targets import TARGETS
g = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')

def angdist(ra1, de1, ra2, de2):
    r = np.radians
    return np.degrees(np.arccos(np.clip(np.sin(r(de1))*np.sin(r(de2)) + np.cos(r(de1))*np.cos(r(de2))*np.cos(r(ra1-ra2)), -1, 1)))

for k, t in TARGETS.items():
    ep = parse(f'data/{k}_gaia_dr4_epoch.vot').get_first_table().to_table()
    tt = np.array(ep['g_obs_time'], float)
    good = np.isfinite(tt)
    parts = []
    for i in range(0, good.sum(), 20):
        chunk = tt[good][i:i+20]
        cond = ' OR '.join(f'(jd_time BETWEEN {x-0.02:.5f} AND {x+0.02:.5f})' for x in chunk)
        parts.append(g.search(f'SELECT jd_time, bjd_fov1, bjd_fov2, ra_fov1, dec_fov1, ra_fov2, dec_fov2, scan_angle_fov1, scan_angle_fov2 FROM gaiadr4.commanded_scan_law WHERE {cond}', maxrec=200000).to_table())
    sl = vstack(parts)
    psi = np.full(len(ep), np.nan); dmin = np.full(len(ep), np.nan); fov = np.zeros(len(ep), int)
    for j, x in enumerate(tt):
        if not np.isfinite(x): continue
        best = (9e9, None, None)
        for f in (1, 2):
            near = np.abs(np.array(sl[f'bjd_fov{f}']) - x) < 0.02
            if not near.any(): continue
            d = angdist(np.array(sl[f'ra_fov{f}'][near]), np.array(sl[f'dec_fov{f}'][near]), t['ra'], t['dec'])
            i = np.argmin(d)
            if d[i] < best[0]: best = (d[i], np.array(sl[f'scan_angle_fov{f}'][near])[i], f)
        dmin[j], psi[j], fov[j] = best
    ep['scan_angle_deg'] = psi; ep['scan_law_sep_deg'] = dmin; ep['fov'] = fov
    keep = [c for c in ep.colnames if c not in ('xp_ccd_info_flags',)]
    ep[keep].write(f'data/{k}_gaia_dr4_epoch_psi.ecsv', overwrite=True)
    print(k, len(ep), 'scan-law rows', len(sl), 'sep deg: median %.3f max %.3f' % (np.nanmedian(dmin), np.nanmax(dmin)))
