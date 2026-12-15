"""Plot host-subtracted photometry with MOSFiT tde_shock posterior light curves; tabulate posteriors."""
import sys, json, glob, h5py, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts'); from targets import TARGETS

COL = {'G': 'k', 'BP': 'C0', 'RP': 'C3', 'u': 'C4', 'gri': 'C2', 'r': 'C1', 'g': 'C2'}
PAR = ['bhmass', 'starmass', 'b', 'beta', 'efficiency', 'frad', 'Rph0', 'lphoto', 'texplosion', 'nhhost', 'variance',
       'Tviscous', 'rp_over_rg', 'shock_efficiency']

def wq(x, w, q):
    i = np.argsort(x); c = np.cumsum(w[i]); c /= c[-1]
    return np.interp(q, c, x[i])

fig, ax = plt.subplots(3, 1, figsize=(10, 13), constrained_layout=True)
summary = {}
for a, (k, t) in zip(ax, TARGETS.items()):
    ev = json.load(open(f'mosfit/{k}.json'))[k]
    fits = glob.glob(f'mosfit/fits/{k}/products/walkers.h5')
    if fits:
        with h5py.File(fits[0], 'r') as hf:   # MOSFiT stores gzip JSON bytes under 'entry_json'
            out = json.loads(np.asarray(hf['entry_json'][:], dtype=np.uint8).tobytes().decode('utf-8'))
        out = out[list(out)[0]]
        mdl = list(out['models'])[0] if isinstance(out['models'], dict) else out['models'][0]
        R = mdl['realizations']
        w = np.array([float(r.get('weight', 1.0)) for r in R]); w /= w.sum()
        # model photometry lives in the event's photometry list, tagged by realization alias (only some realizations)
        byreal = {}
        for p in out['photometry']:
            if 'realization' in p: byreal.setdefault(p['realization'], []).append(p)
        alias = np.array([r['alias'] for r in R]); has = np.isin(alias, list(byreal))
        rng = np.random.default_rng(0); ww = w * has; ww /= ww.sum()
        for j in rng.choice(len(R), size=min(80, has.sum()), p=ww, replace=True):
            ph = byreal[R[j]['alias']]
            for b in {p['band'] for p in ph}:
                pp = sorted([p for p in ph if p['band'] == b and 'magnitude' in p], key=lambda p: float(p['time']))
                if not pp: continue
                tt = np.array([float(p['time']) for p in pp]); mm = np.array([float(p['magnitude']) for p in pp])
                a.plot(tt, 10 ** (-0.4 * (mm - 23.9)), color=COL.get(b, '0.5'), alpha=0.06, lw=1)
        s = {}
        for p in PAR:
            v = np.array([float(r['parameters'][p]['value']) if p in r['parameters'] else np.nan for r in R])
            if np.all(np.isnan(v)): continue
            ok = np.isfinite(v)
            s[p] = [wq(v[ok], w[ok], q) for q in (0.16, 0.5, 0.84)]
        s['score'] = mdl.get('score')
        s['n_real'] = len(R)
        summary[k] = s
    for p in ev['photometry']:
        b = p['band']; tt = float(p['time']); m = float(p['magnitude'])
        f = 10 ** (-0.4 * (m - 23.9)); mk = {'GaiaDR3': 'o', 'MegaCam': 's', 'DECam': 'D'}[p['instrument']]
        if p.get('upperlimit'):
            a.plot(tt, f, marker='v', ms=4, color=COL[b], alpha=0.35, ls='none')
        else:
            e = f * float(p['e_magnitude']) / 1.0857
            a.errorbar(tt, f, e, marker=mk, ms=5 if mk != 'o' else 3.5, color=COL[b], ls='none',
                       mec='k' if mk != 'o' else None, label=f"{p['instrument']} {b}")
    a.axvline(t['mjd_xray'], color='m', ls='--', label='eROSITA X-ray peak')
    h, l = a.get_legend_handles_labels(); u = dict(zip(l, h)); a.legend(u.values(), u.keys(), fontsize=8, ncol=2)
    a.set_title(f"{t['name']}  (z = {t['z']})", loc='left'); a.set_ylabel('host-subtracted F_ν [µJy]'); a.set_xlabel('MJD')
    a.set_ylim(-5, None)
fig.savefig('out/mosfit_tde_shock_fits.png', dpi=110)
json.dump(summary, open('out/mosfit_tde_shock_posteriors.json', 'w'), indent=1, default=float)
for k, s in summary.items():
    print(k, 'realizations', s['n_real'])
    for p, v in s.items():
        if isinstance(v, list): print(f'   {p:17s} {v[1]:11.4g}  (+{v[2]-v[1]:.3g} / -{v[1]-v[0]:.3g})')
