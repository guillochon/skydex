#!/usr/bin/env python3
"""PG 0812+482: Gaia-only orbit, zero-point-corrected velocities, companion mass and TESS pulsations.
Needs numpy and scipy (matplotlib for the figure: --figure out.png). Runs in about a minute from the CSV files beside it."""
import csv, os, sys
import numpy as np
from scipy.optimize import minimize
H = os.path.dirname(os.path.abspath(__file__))
rd = lambda f: list(csv.DictReader(open(os.path.join(H, f))))
rng = np.random.default_rng(5)
LINES = ['Ha', 'Hb', 'Hg', 'Hd', 'He8']

# ---------- 1. Gaia-only orbit (74 along-scan transits; Thiele-Innes constants solved linearly) ----------
G = rd('gaia_transits.csv')
t, th, w, s, pf = (np.array([float(r[k]) for r in G]) for k in ('t_yr', 'scan_rad', 'al_mas', 'err', 'plx_factor'))
sn, cs, T0, JIT = np.sin(th), np.cos(th), 2017.5, 0.04
V = s**2 + JIT**2

def ecc_anom(M, e):
    E = M + e*np.sin(M)
    for _ in range(25): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return E

def fit(P, e, tp):
    E = ecc_anom(2*np.pi*(t-tp)/P, e); X, Y = np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E)
    A = np.array([sn, cs, pf, sn*(t-T0), cs*(t-T0), X*cs, X*sn, Y*cs, Y*sn]).T
    C = np.linalg.inv(A.T@(A/V[:, None])); p = C@(A.T@(w/V)); return ((w-A@p)**2/V).sum(), p, C

obj = lambda q: 1e9 if not (0 <= q[1] < .5 and 2 < q[0] < 4) else fit(*q)[0]
q = min((minimize(obj, [2.75, .05, T0+x*2.75], method='Nelder-Mead') for x in (-.3, 0, .3)), key=lambda r: r.fun).x
l, D = obj(q), []
for i in range(24000):
    p = q + rng.normal(size=3)*[.008, .02, .15]; lp = obj(p)
    if np.log(rng.random()) < (l-lp)/2: q, l = p, lp
    if i > 900 and i % 30 == 0:
        _, m, C = fit(*q); x = rng.multivariate_normal(m, C); A, B, F, g = x[5:]
        u, v = (A*A+B*B+F*F+g*g)/2, A*g-B*F; a0 = np.sqrt(u+np.sqrt(u*u-v*v))
        x1, x2 = np.arctan2(B-F, A+g), np.arctan2(-B-F, A-g); om, Om = (x1+x2)/2, (x1-x2)/2
        om -= np.pi*np.round(Om/np.pi)                 # keep every draw on one node branch (Omega near 2 deg, not 182)
        D.append((*q, om, a0, np.arccos(v/a0**2), x[2]))
D = np.array(D); P, e, tp, om, a0, inc, plx = D.T
plc = plx + 0.0521                                   # Gaia DR4 parallax bias for this star
K = 2*np.pi*a0/plc*np.sin(inc)*149597870.7/(P*365.25*86400)/np.sqrt(1-e**2); fm = (a0/plc)**3/P**2
pc = lambda x: '%.4g (%.4g-%.4g)' % tuple(np.percentile(x, [50, 16, 84]))
print('P [d]', pc(P*365.25), '| e', pc(e), '95%% < %.3f' % np.percentile(e, 95), '| a0', pc(a0), '| i', pc(np.degrees(inc)))
print('astrometric K [km/s]', pc(K), '| mass function', pc(fm), '| light-travel amplitude a1 sin i/c = %.0f s' % np.median(K*P*365.25*86400/2/np.pi/299792.458))

# ---------- 2. Velocities, with per-line zero points from F/G comparison stars with Gaia velocities ----------
Z = {}
for r in rd('control_offsets.csv'): Z.setdefault((r['survey'], r['line']), []).append(float(r['offset']))
ZP = {k: (np.median(x), 1.85*np.median(abs(np.array(x)-np.median(x)))/np.sqrt(len(x)), len(x)) for k, x in Z.items()}
print('\nzero points [km/s] against one common F/G template')
for sv in ('BOSS', 'SDSS1', 'LAM0', 'LAM1', 'LAM2'): print(' ', sv, ' '.join('%s %+.1f+-%.1f (%d)' % (n, *ZP[sv, n]) for n in LINES))
LV = {}
for r in rd('line_velocities.csv'): LV.setdefault((float(r['mjd']), r['survey']), {})[r['line']] = (float(r['v_rel_kms']), float(r['err_kms']))

def table(corr, lines=LINES):
    o = []
    for (m, sv), d in LV.items():
        a = np.array([d[n][0]-(ZP[sv, n][0] if corr else 0) for n in lines]); w_ = np.array([d[n][1] for n in lines])**-2.
        mu = (a*w_).sum()/w_.sum(); c = ((a-mu)**2*w_).sum()/max(len(a)-1, 1); o.append((m, sv, mu, w_.sum()**-.5*max(1, c**.5)))
    return np.array([x[0] for x in o]), np.array([x[1] for x in o]), np.array([x[2] for x in o]), np.array([x[3] for x in o])

yr = lambda m: 2000+(np.asarray(m, float)-51544.5)/365.25
def shape(y, d):
    E = ecc_anom(2*np.pi*(y-d[2])/d[0], d[1]); nu = 2*np.arctan2(np.sqrt(1+d[1])*np.sin(E/2), np.sqrt(1-d[1])*np.cos(E/2))
    return np.cos(nu+d[3])+d[1]*np.cos(d[3])
def fitK(tab, sys_, drop=()):
    m, sv, v, er = tab; k = ~np.isin(sv, drop); m, sv, v, er = m[k], sv[k], v[k], er[k]
    C = np.diag(er**2+4.) + sys_**2*(sv[:, None] == sv[None, :]); iC = np.linalg.inv(C); r = []; c = []
    for d in D[::3]:
        A = np.c_[np.ones(len(m)), shape(yr(m), d)]; N = np.linalg.inv(A.T@iC@A); p = N@(A.T@iC@v); rr = v-A@p
        r.append(rng.normal(p[1], N[1, 1]**.5)); c.append(rr@iC@rr)
    return np.median(r), np.std(r), np.median(c), v@iC@v-(iC@v).sum()**2/iC.sum()
def heldout(tab):
    m, sv, v, er = tab; b = sv == 'BOSS'; o = ~b; wt = 1/(er[o]**2+25); p = []
    for d, k in zip(D, K):
        y = v[o]+rng.normal(size=o.sum())*wt**-.5; p.append((wt*(y-k*shape(yr(m[o]), d))).sum()/wt.sum()+k*shape(yr(59640), d))
    return np.mean(p), np.std(p), np.average(v[b], weights=er[b]**-2)
# Gaia fixes the node only modulo 180 deg; choose the branch the velocities want
if fitK(table(1), 5)[0] < 0: D[:, 3] += np.pi
for lab, c, ln in (('uncorrected', 0, LINES), ('corrected', 1, LINES), ('corrected, no H-eps/H8', 1, LINES[:4]), ('corrected, Ha+Hb only', 1, LINES[:2])):
    T_ = table(c, ln); print('\n'+lab, ' '.join('%s %.1f+-%.1f' % x for x in zip(T_[1], T_[2], T_[3]) if x[0] != 'BOSS'))
    for sy in (3, 6): print('  survey scatter %d km/s: K = %.1f +- %.1f, chi2 orbit %.1f, constant %.1f' % (sy, *fitK(T_, sy)))
    print('  held-out BOSS velocity: predicted %.1f +- %.1f, measured %.1f' % heldout(T_))
for x in ('BOSS', 'SDSS1', 'LAM0', 'LAM1', 'LAM2'): print('  corrected, drop %s: K = %.1f +- %.1f' % (x, *fitK(table(1), 5, (x,))[:2]))

# ---------- 3. Companion mass ----------
print('\ncompanion mass [Msun], with 0.02 mas extra error on parallax zero point and on orbit size')
n = 40000; i = rng.integers(0, len(D), n); f = ((a0[i]+rng.normal(0, .02, n))/(plc[i]+rng.normal(0, .02, n)))**3/P[i]**2
for lab, m1 in (('M1 0.47+-0.03', rng.normal(.47, .03, n)), ('M1 0.40+-0.05', rng.normal(.40, .05, n)), ('M1 0.30+-0.05', rng.normal(.30, .05, n)), ('M1 flat 0.25-0.50', rng.uniform(.25, .5, n))):
    m1 = np.clip(m1, .15, .8); M = f+m1
    for _ in range(80): M = (f*(m1+M)**2)**(1/3)
    print(' ', lab, 'M2 =', pc(M), 'P(>1.37) %.2f P(<1.2) %.2f' % ((M > 1.37).mean(), (M < 1.2).mean()))

# ---------- 4. TESS periodogram (three sectors, powers added) ----------
W = {}
for r in rd('tess_10min.csv'): W.setdefault(int(r['sector']), []).append((float(r['btjd']), float(r['ppt'])))
W = [np.array(x).T for x in W.values()]; fr = np.arange(6, 60, 1/27/5); per = 86400/fr
CS = [(np.cos(2*np.pi*np.outer(fr, x[0])).astype('f4'), np.sin(2*np.pi*np.outer(fr, x[0])).astype('f4')) for x in W]
def power(Y): return np.array([((c@y.astype('f4'))**2+(s_@y.astype('f4'))**2)/(len(y)*y.var()) for (c, s_), y in zip(CS, Y)])
PW = power([x[1]-x[1].mean() for x in W]); Zp = PW.sum(0)
mx = np.array([power([rng.permutation(x[1]-x[1].mean()) for x in W]).sum(0).max() for _ in range(200)]); thr = np.percentile(mx, 99)
print('\nTESS: highest summed power in 200 shuffles: median %.1f, 99%% %.1f, max %.1f' % (np.median(mx), thr, mx.max()))
z = Zp.copy()
for _ in range(6):
    j = np.argmax(z); print('  %.0f s (%.2f /d): power %.1f, per sector %s, amplitude %.1f ppt, shuffles above it %d/200' % (per[j], fr[j], z[j], np.round(PW[:, j], 1), np.mean([2*np.sqrt(PW[k, j]*W[k][1].var()/W[k].shape[1]) for k in range(3)]), (mx >= z[j]).sum())); z[abs(fr-fr[j]) < .06] = 0

# ---------- 5. Figure ----------
if '--figure' in sys.argv:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'text.color': '#191919', 'axes.labelcolor': '#666666', 'xtick.color': '#666666', 'ytick.color': '#666666', 'axes.edgecolor': '#bbbbbb'})
    c3 = ['#257de0', '#f47230', '#00b894']; fig, ax = plt.subplots(3, 1, figsize=(7.4, 10.4)); a = ax[0]
    for (sv, lab, mk), c, dx in zip((('BOSS', 'SDSS-V BOSS (2022)', 'o'), ('SDSS1', 'SDSS-I (2000)', 's'), ('LAM1', 'LAMOST (2015)', '^')), c3, (-.12, 0, .12)):
        a.errorbar(np.arange(5)+dx, [ZP[sv, n][0] for n in LINES], [ZP[sv, n][1] for n in LINES], fmt=mk, ms=8, color=c, label=lab)
    a.set_xticks(range(5), ['Hα', 'Hβ', 'Hγ', 'Hδ', 'Hε + H8']); a.axhline(0, color='#bbbbbb', lw=1, zorder=0); a.set_ylabel('Velocity offset (km/s)'); a.legend(frameon=False, loc='upper left')
    a.set_title('Comparison stars: BOSS blue lines read 12-25 km/s too red', loc='left', fontsize=11)
    a = ax[1]; d = np.median(D[:, :3], 0); b = D[np.argmin(((D[:, :3]-d)**2/D[:, :3].var(0)).sum(1))]; gy = np.linspace(2000, 2023, 900)
    for off, cr, c, mk, lab in ((0, 0, '#9a9a9a', 'x', 'as measured'), (0, 1, c3[0], 'o', 'zero points corrected')):
        m, sv, v, er = table(cr); o = sv != 'BOSS'; ww = 1/(er[o]**2+25); g0 = (ww*(v[o]-np.median(K)*shape(yr(m[o]), b))).sum()/ww.sum()
        X = np.append(yr(m[o]), yr(59640)); Yv = np.append(v[o], np.average(v[~o], weights=er[~o]**-2))-g0; Ye = np.append(np.hypot(er[o], 5), 5)
        a.errorbar(X+(.12 if cr == 0 else 0), Yv, Ye, fmt=mk, ms=8, color=c, label=lab, zorder=2+cr)
    a.plot(gy, np.median(K)*shape(gy, b), color='#191919', lw=1, label='orbit from Gaia astrometry (only its mean level is fitted)'); a.set_ylim(-42, 58); a.legend(frameon=False, loc='upper left', fontsize=9)
    a.annotate('BOSS, 13 nights', (yr(59640), 14), (2017.6, 25), color='#666666', arrowprops=dict(arrowstyle='-', color='#bbbbbb')); a.set_ylabel('Subdwarf velocity (km/s)'); a.set_xlabel('Year'); a.set_title('With the correction, BOSS falls where the orbit puts it', loc='left', fontsize=11)
    a = ax[2]; a.plot(per, Zp, color=c3[0], lw=.8); a.axhline(thr, color='#666666', ls='--', lw=1); a.text(9950, thr+.5, '99% noise level', color='#666666', ha='right'); a.set_xlim(1440, 10000); a.set_ylim(0, 33)
    for x in (4460, 5859, 6811): a.text(x, Zp[abs(per-x) < 25].max()+.7, '%d s' % x, ha='center')
    a.set_xlabel('Period (seconds)'); a.set_ylabel('TESS power, 3 sectors added'); a.set_title('The subdwarf pulsates', loc='left', fontsize=11)
    fig.tight_layout(); fig.savefig(sys.argv[sys.argv.index('--figure')+1], dpi=130)
