"""Place the three triad TDEs in the context of the known optical TDE population.

Literature tables (numbers transcribed from the arXiv LaTeX sources, cited in the figure):
  Nicholl et al. 2022, MNRAS 515, 5604 (arXiv:2201.02649), Table 1: MOSFiT `tde` fits to 32 optical TDEs.
  Yao et al. 2023, ApJL 955, L6 (arXiv:2303.06523), Tables 4 and 5: ZTF flux-limited sample of 33 TDEs
      (rest-frame peak L_g, half-max decline time, host-scaling log M_BH from M_gal).
Delayed X-ray brightenings: OGLE16aaa 182 +/- 5 d (Kajava+2020, arXiv:2006.11179), AT2019azh ~200 d
  (Liu+2022, arXiv:1912.06081), ASASSN-15oi ~1 yr (Gezari+2017, arXiv:1712.03968).

Our values: tde_shock posteriors from mosfit/fits/{k} (v2 host subtraction); peak luminosity and decline time from
the host-subtracted Gaia G light curves (out/gaia_hostsub.ecsv), K-corrected to rest-frame g with a blackbody.
Writes data/literature/*.csv, out/population_context.png and out/population_context.json.
"""
import re, sys, json, h5py, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
from astropy.cosmology import FlatLambdaCDM
sys.path.insert(0, 'scripts'); from targets import TARGETS

LIT = 'data/literature'
SRC_N22 = sys.argv[1] if len(sys.argv) > 1 else None     # paper.tex of arXiv:2201.02649 (only needed to re-extract)
SRC_Y23 = sys.argv[2] if len(sys.argv) > 2 else None     # main.tex of arXiv:2303.06523
NUM = r'(-?[\d.]+)(?:\$?\^\{\+?([\d.]+)\}_\{-?([\d.]+)\}|_\{-([\d.]+)\}\^\{\+([\d.]+)\})?'

def strip(s): return re.sub(r'[\$\\{}]|\^\*|\^[a-z]', '', s).strip()

def val(s):
    s = s.replace('$', '').strip()
    m = re.match(r'(-?[\d.]+)', s)
    return float(m.group(1)) if m else np.nan

if SRC_N22:
    tex = open(SRC_N22, encoding='utf-8').read()
    body = tex[tex.index(r'\label{tab:tdes}') - 12000:tex.index(r'\label{tab:tdes}')]
    body = body[body.index(r'\hline'):]
    rows = []
    for line in body.splitlines():
        c = [x.strip() for x in line.split('&')]
        if len(c) < 10 or c[0].startswith('TDE'): continue
        rows.append(dict(name=re.sub(r'\$\^\w+\$', '', c[0]).strip(), type=strip(c[1]).replace('*', ''),
                         xray=('*' in c[1]), logMbh=val(c[2]), Mstar=val(c[3]), b=val(c[4]), logeps=val(c[5]),
                         logRph0=val(c[6]), lph=val(c[7])))
    Table(rows).write(f'{LIT}/nicholl2022_mosfit_table1.csv', overwrite=True)
if SRC_Y23:
    tex = open(SRC_Y23, encoding='utf-8').read()
    lc = tex[tex.index(r'\label{tab:lc_pars}'):]; lc = lc[lc.index(r'\startdata'):lc.index(r'\enddata')]
    rows = []
    for line in lc.splitlines():
        c = [x.strip() for x in line.split('&')]
        if len(c) < 13: continue
        rows.append(dict(name=c[1], logLg=float(c[5]), logLbb=float(c[6]), logTbb=float(c[4]),
                         t_rise=val(c[8]), t_decl=val(c[9])))
    Lt = Table(rows)
    hs = tex[tex.index(r'\label{tab:host_pars}'):]; hs = hs[hs.index(r'\startdata'):hs.index(r'\enddata')]
    host = {}
    for blk in re.split(r'\\\\\s*\n', hs):
        c = [x.strip() for x in blk.replace('\n', ' ').split('&')]
        if len(c) < 10: continue
        host[c[1]] = (val(c[2]), val(c[8].split('\\pm')[0]))
    Lt['logMgal'] = [host[n][0] for n in Lt['name']]; Lt['logMbh_host'] = [host[n][1] for n in Lt['name']]
    Lt.write(f'{LIT}/yao2023_lc_host.csv', overwrite=True)

N22 = Table.read(f'{LIT}/nicholl2022_mosfit_table1.csv')
Y23 = Table.read(f'{LIT}/yao2023_lc_host.csv')

# ---------- our events ----------
cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
LAM_G, LAM_g = 6218e-8, 4770e-8                        # Gaia G pivot; rest-frame g as in Yao+23 (ZTF g) [cm]
def bb_nuLnu(lam, T):                                  # nu*B_nu up to a constant
    x = 1.4388 / (lam * T); return lam ** -4 / np.expm1(x)
HOST_LOGM = {'J161001': (6.7, 6.9), 'J064449': (6.7, 7.0), 'J145622': (6.9, 7.1)}   # Reines & Volonteri 2015, this work
MSIG_LOGM = {'J161001': (7.0, 7.9), 'J064449': (7.0, 8.1), 'J145622': (7.7, 8.1)}    # M-sigma (via Zahid+16 sigma)
DELAY = {'J161001': (1106, 'X-ray off in eRASS1, on in eRASS2'), 'J064449': (558, 'first optical point; peak earlier'),
         'J145622': (404, '')}
T = Table.read('out/gaia_hostsub.ecsv')
ours = {}
for k, t in TARGETS.items():
    z = t['z']; DL = cosmo.luminosity_distance(z).to('cm').value
    g = T[(T['target'] == k) & (T['band'] == 'G') & (T['phase'] == 'flare')]; g.sort('mjd')
    mjd, f = np.array(g['mjd'], float), np.array(g['diff_ujy'], float)
    # average same-day transits
    days = np.unique(np.round(mjd)); mjd = np.array([mjd[np.round(mjd) == d].mean() for d in days])
    f = np.array([f[np.round(np.array(g['mjd'], float)) == d].mean() for d in days])
    ip = int(np.argmax(f)); fpk, tpk = f[ip], mjd[ip]
    after = np.where(f[ip:] < fpk / 2)[0]
    j = ip + after[0]; t_half = np.interp(fpk / 2, [f[j], f[j - 1]], [mjd[j], mjd[j - 1]])
    t_decl = (t_half - tpk) / (1 + z)
    nuLnu_obs = 4 * np.pi * DL ** 2 * (2.998e10 / LAM_G) * fpk * 1e-29      # = rest nuL_nu at LAM_G/(1+z)
    Ls = [nuLnu_obs * bb_nuLnu(LAM_g, Tb) / bb_nuLnu(LAM_G / (1 + z), Tb) for Tb in (1.5e4, 2.2e4, 3.0e4)]
    with h5py.File(f'mosfit/fits/{k}/products/walkers.h5', 'r') as hf:
        out = json.loads(np.asarray(hf['entry_json'][:], dtype=np.uint8).tobytes().decode())
    R = out[k]['models'][0]['realizations']; w = np.array([float(r['weight']) for r in R]); w /= w.sum()
    def q(p, f=lambda x: x):
        v = f(np.array([float(r['parameters'][p]['value']) for r in R])); i = np.argsort(v); c = np.cumsum(w[i])
        return [float(np.interp(x, c, v[i])) for x in (0.16, 0.5, 0.84)]
    ours[k] = dict(name=t['name'], z=z, peak_G_ujy=float(fpk), peak_mjd=float(tpk),
                   peak_is_lower_limit=bool(ip == 0 and k == 'J064449'),
                   logLg=[float(np.log10(x)) for x in Ls], t_half_decline_rest=float(t_decl),
                   logMbh=q('bhmass', np.log10), Mstar=q('starmass'), b=q('b'),
                   logMbh_host_RV15=HOST_LOGM[k], logMbh_Msigma=MSIG_LOGM[k], delay_obs_d=DELAY[k][0])
    print(k, f"peak G {fpk:.1f} uJy @ {tpk:.0f}; log L_g {np.log10(Ls[1]):.2f} [{np.log10(Ls[0]):.2f}-{np.log10(Ls[2]):.2f}];"
             f" t1/2,decl (rest) {t_decl:.0f} d; log M_BH {ours[k]['logMbh'][1]:.2f}")
json.dump(ours, open('out/population_context.json', 'w'), indent=1)

# ---------- figure ----------
C = {'J161001': '#d62728', 'J064449': '#1f77b4', 'J145622': '#2ca02c'}
MK = {'J161001': '*', 'J064449': 'D', 'J145622': 's'}
fig, ax = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)

# (a) black-hole masses
a = ax[0, 0]
a.hist(N22['logMbh'], bins=np.arange(5, 8.01, 0.25), color='0.75', label='MOSFiT tde fits, 32 optical TDEs (N22)')
a.hist(Y23['logMbh_host'], bins=np.arange(5, 8.51, 0.25), histtype='step', color='k', lw=1.5,
       label='host $M_{\\rm gal}$ scaling, ZTF sample (Y23)')
for i, (k, o) in enumerate(ours.items()):
    y = 12.5 - 1.7 * i
    a.errorbar(o['logMbh'][1], y, xerr=[[o['logMbh'][1] - o['logMbh'][0]], [o['logMbh'][2] - o['logMbh'][1]]],
               fmt=MK[k], color=C[k], ms=11 if MK[k] == '*' else 7, capsize=3, label=f'{k}: tde_shock fit')
    a.plot(o['logMbh_host_RV15'], [y - 0.35] * 2, color=C[k], lw=4, alpha=0.5)
    a.plot(o['logMbh_Msigma'], [y - 0.6] * 2, color=C[k], lw=1.5, ls=':')
a.plot([], [], color='0.4', lw=4, alpha=0.5, label='host: $M_*$ (RV15) range'); a.plot([], [], color='0.4', ls=':', label='host: M–σ range')
a.set_xlabel(r'$\log\,(M_{\rm BH}/M_\odot)$'); a.set_ylabel('number of TDEs'); a.set_xlim(5, 8.5); a.set_ylim(0, 21)
a.legend(fontsize=7.5, loc='upper left', ncol=2); a.set_title('(a) Black-hole mass', loc='left')

# (b) star mass vs impact parameter
a = ax[0, 1]
for typ, m in (('H', 'o'), ('H+He', '^'), ('He', 'v'), ('Unknown', 'x')):
    s = N22[N22['type'] == typ]; a.scatter(s['b'], s['Mstar'], marker=m, color='0.55', s=25, label=f'N22 TDE-{typ}' if typ != 'Unknown' else 'N22 unclassified')
for k, o in ours.items():
    a.errorbar(o['b'][1], o['Mstar'][1], xerr=[[o['b'][1] - o['b'][0]], [o['b'][2] - o['b'][1]]],
               yerr=[[o['Mstar'][1] - o['Mstar'][0]], [o['Mstar'][2] - o['Mstar'][1]]],
               fmt=MK[k], color=C[k], ms=12 if MK[k] == '*' else 7, capsize=3, label=k)
a.set_yscale('log'); a.set_xlabel('scaled impact parameter $b$ (1 ≈ full disruption)'); a.set_ylabel(r'$M_*\ [M_\odot]$')
a.legend(fontsize=7.5, ncol=2); a.set_title('(b) Disrupted star', loc='left')

# (c) peak luminosity vs decline time
a = ax[1, 0]
a.scatter(Y23['t_decl'], Y23['logLg'], color='0.55', s=25, label='ZTF flux-limited sample (Y23)')
for k, o in ours.items():
    L = o['logLg']; xe = None
    a.errorbar(o['t_half_decline_rest'], L[1], yerr=[[L[1] - L[0]], [L[2] - L[1]]], fmt=MK[k], color=C[k],
               ms=12 if MK[k] == '*' else 7, capsize=3, label=k + (' (peak unobserved: $L$ is a lower limit;\n decline timed from first detection)' if o['peak_is_lower_limit'] else ''))
    if o['peak_is_lower_limit']:
        a.annotate('', xy=(o['t_half_decline_rest'], L[1] + 0.3), xytext=(o['t_half_decline_rest'], L[1]),
                   arrowprops=dict(arrowstyle='->', color=C[k]))
a.set_xlim(0, 140); a.set_xlabel(r'rest-frame half-max decline time $t_{1/2,\rm decl}$ [d]'); a.set_ylabel(r'peak $\log\,\nu L_\nu(g)$ [erg s$^{-1}$]')
a.legend(fontsize=7.5); a.set_title('(c) Peak luminosity and decline', loc='left')

# (d) optical -> X-ray delays
a = ax[1, 1]
lit = [('OGLE16aaa', 182, 'Kajava+20'), ('AT2019azh', 200, 'Liu+22'), ('ASASSN-15oi', 365, 'Gezari+17')]
for i, (n, d, ref) in enumerate(lit):
    a.barh(i, d, color='0.7'); a.text(d + 15, i, f'{n} ({ref})', va='center', fontsize=8)
for j, (k, o) in enumerate(ours.items()):
    i = len(lit) + j; d = o['delay_obs_d'] / (1 + o['z'])
    a.barh(i, d, color=C[k], alpha=0.8)
    lab = {'J161001': 'X-ray off in eRASS1, on in eRASS2',
           'J064449': 'optical peak unobserved (earlier)',
           'J145622': 'X-ray onset before eRASS1 unconstrained'}[k]
    a.text(d + 15, i, f'{k}: {lab}', va='center', fontsize=8)
    if k == 'J064449': a.annotate('', xy=(d + 120, i - 0.3), xytext=(d, i - 0.3), arrowprops=dict(arrowstyle='->', color=C[k]))
a.set_yticks([]); a.set_xlim(0, 1500); a.set_xlabel('rest-frame delay, optical peak → X-ray brightening / first X-ray detection [d]')
a.set_title('(d) Optical-to-X-ray delays', loc='left')

fig.suptitle('The eROSITA "optically dark" triad in the optical TDE population\n'
             'N22 = Nicholl et al. 2022 (arXiv:2201.02649); Y23 = Yao et al. 2023 (arXiv:2303.06523); '
             'RV15 = Reines & Volonteri 2015', fontsize=11)
fig.savefig('out/population_context.png', dpi=110)
