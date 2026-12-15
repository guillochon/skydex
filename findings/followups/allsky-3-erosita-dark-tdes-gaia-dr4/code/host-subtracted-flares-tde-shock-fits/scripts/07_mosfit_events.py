"""Build MOSFiT (OAC-format) event files from the host-subtracted photometry.

Gaia DR4 G/BP/RP (04_gaia_hostsub) + CFHT/DECam difference fluxes (06_image_diff, adopted aperture, flare pairs).
Points with S/N >= 3 become AB magnitudes; the rest become 3-sigma upper limits.
BP/RP transits whose flux departs from the same-transit G by more than 4 sigma_BP/RP + |G| are dropped
(isolated large BP/RP outliers, e.g. RP = 986 uJy at J064449 MJD 58852 when G = 11 uJy).
The DECam z 2018Oct - 2019Feb difference is flare-minus-flare (a lower limit), so it is not used.
"""
import sys, json, numpy as np
from astropy.table import Table
sys.path.insert(0, 'scripts'); from targets import TARGETS

EBV = {'J161001': 0.0142, 'J064449': 0.1012, 'J145622': 0.1011}   # IRSA, Schlafly & Finkbeiner 2011
PAD_BEFORE = 300.0   # days of quiescent Gaia upper limits kept before the first flare transit

G = Table.read('out/gaia_hostsub.ecsv'); I = Table.read('out/image_diff_phot.ecsv')
I = I[I['adopted'] & (I['kind'] == 'flare')]

def entry(mjd, f, e, band, tel, inst):
    d = dict(time=f'{mjd:.4f}', u_time='MJD', band=band, telescope=tel, instrument=inst, system='AB', source='1')
    if f / e >= 3:
        d.update(magnitude=f'{23.9 - 2.5 * np.log10(f):.4f}', e_magnitude=f'{1.0857 * e / f:.4f}')
    else:
        d.update(magnitude=f'{23.9 - 2.5 * np.log10(max(f, 0) + 3 * e):.4f}', upperlimit=True)
    return d

for k, t in TARGETS.items():
    g = G[G['target'] == k]
    fl = g[g['in_flare_window'] & (g['band'] == 'G') & (g['diff_ujy'] / g['diff_err_ujy'] > 5)]
    t0 = fl['mjd'].min() - PAD_BEFORE
    g = g[g['mjd'] >= t0]
    phot = []
    gG = g[g['band'] == 'G']
    for r in g:
        if r['band'] != 'G':
            m = gG[np.abs(gG['mjd'] - r['mjd']) < 0.05]
            if len(m) == 0 or abs(r['diff_ujy'] - m['diff_ujy'][0]) > 4 * r['diff_err_ujy'] + abs(m['diff_ujy'][0]):
                continue
        phot.append(entry(r['mjd'], r['diff_ujy'], r['diff_err_ujy'], r['band'], 'Gaia', 'GaiaDR3'))
    ii = I[I['target'] == k]
    for b in np.unique(ii['band']):
        s = ii[ii['band'] == b]
        for mjd in np.unique(np.round(s['mjd'], 3)):
            q = s[np.abs(s['mjd'] - mjd) < 0.01]
            w = 1 / q['err_tot_ujy'] ** 2; f = np.sum(w * q['diff_ujy']) / np.sum(w)
            e = max(1 / np.sqrt(np.sum(w)), q['err_tot_ujy'].min())   # pairs share the epoch image: do not beat the best single pair
            inst = q['mosfit_band'][0].split('.')[0]
            tel = 'CFHT' if inst == 'MegaCam' else 'CTIO'
            phot.append(entry(mjd, f, e, b, tel, inst))
    phot.sort(key=lambda d: float(d['time']))
    ev = {k: dict(name=k, alias=[dict(value=k, source='1'), dict(value=t['name'], source='1')],
                  sources=[dict(name='Host-subtracted Gaia DR4 + CFHT/DECam difference photometry (this work)', alias='1')],
                  redshift=[dict(value=str(t['z']), source='1')], ebv=[dict(value=str(EBV[k]), source='1')],
                  photometry=phot)}
    json.dump(ev, open(f'mosfit/{k}.json', 'w'), indent=1)
    det = [p for p in phot if not p.get('upperlimit')]
    print(k, f'{len(phot)} points ({len(det)} detections), MJD {phot[0]["time"]}..{phot[-1]["time"]}, bands',
          sorted({(p['instrument'], p['band']) for p in det}))
