"""Weighted (dynesty) corner plots of the tde_shock posteriors, v2 host subtraction: out/corner_{k}.png."""
import sys, json, h5py, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import corner
sys.path.insert(0, 'scripts'); from targets import TARGETS

# (parameter, label, take log10?, prior range shown as dotted lines or None)
PAR = [('bhmass', r'$\log M_{\rm BH}$', True), ('starmass', r'$M_*$', False), ('b', r'$b$', False),
       ('efficiency', r'$\log\epsilon$', True), ('frad', r'$\log f_{\rm rad}$', True), ('lphoto', r'$l_{\rm ph}$', False),
       ('Rph0', r'$\log R_{\rm ph,0}$', True), ('texplosion', r'$t_{\rm exp}$', False), ('nhhost', r'$\log N_{\rm H}$', True),
       ('variance', r'$\log\sigma$', True)]
DER = [('beta', r'$\beta$', False), ('Tviscous', r'$\log T_{\rm visc}$', True)]

for k, t in TARGETS.items():
    with h5py.File(f'mosfit/fits/{k}/products/walkers.h5', 'r') as hf:
        out = json.loads(np.asarray(hf['entry_json'][:], dtype=np.uint8).tobytes().decode())
    R = out[k]['models'][0]['realizations']
    w = np.array([float(r['weight']) for r in R]); w /= w.sum()
    cols, labs = [], []
    for p, lab, lg in PAR + DER:
        v = np.array([float(r['parameters'][p]['value']) for r in R])
        cols.append(np.log10(v) if lg else v); labs.append(lab)
    X = np.vstack(cols).T
    neff = 1 / np.sum(w ** 2)
    # robust plotting ranges: weighted 0.1-99.9% (keeps sparse tails from squashing the bulk)
    rng = []
    for j in range(X.shape[1]):
        i = np.argsort(X[:, j]); c = np.cumsum(w[i])
        lo, hi = np.interp([0.001, 0.999], c, X[i, j]); pad = 0.05 * (hi - lo + 1e-9); rng.append((lo - pad, hi + pad))
    fig = corner.corner(X, weights=w, labels=labs, range=rng, bins=30, smooth=1.0, quantiles=[0.16, 0.5, 0.84],
                        show_titles=True, title_fmt='.3g', title_kwargs=dict(fontsize=9), label_kwargs=dict(fontsize=11),
                        plot_datapoints=False, fill_contours=True, levels=(0.393, 0.865, 0.989), color='k')
    fig.suptitle(f"{t['name']}  —  MOSFiT tde_shock, Gaia host model v2  (N_eff = {neff:.0f} of {len(R)} samples; "
                 r'last two parameters derived)', fontsize=14, y=1.01)
    fig.savefig(f'out/corner_{k}.png', dpi=70, bbox_inches='tight'); plt.close(fig)
    print(k, 'N_eff', round(neff), 'of', len(R))
