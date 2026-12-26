"""TIC 447960604: independent TESS photometry and tests of the second set of dips.

Usage: python dips.py fetch | fits | scan | aliases | duration | images | neighbours   (needs numpy, scipy, astropy, requests)
Each step prints its result; cutouts go to ./cuts. Times are BTJD = BJD_TDB - 2457000. Depths in ppt.
"""
import sys, os, io, zipfile, time, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.signal import medfilt
RA, DE = 136.071666, -42.974140
SECT = (8, 9, 35, 36, 62, 89, 110, 111)
A = [(8, 1522.861), (36, 2286.057), (110, 4357.769)]      # published 109.035-d transits
B = [(9, 1566.270), (89, 3746.733), (110, 4369.663)]      # second set
PB = (B[2][1] - B[0][1]) / 9                                # 311.488 d
AR, PA = 118.8, 109.035                                     # published a/R* and period: stellar density for a circular orbit

def fetch():
    import requests
    os.makedirs('cuts', exist_ok=True)
    for s in SECT:
        f = f'cuts/447960604_s{s}.zip'
        if not os.path.exists(f):
            r = requests.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut', params=dict(ra=RA, dec=DE, y=15, x=15, sector=s), timeout=280)
            r.raise_for_status(); open(f, 'wb').write(r.content)
        print(f, os.path.getsize(f))

def load(s):
    z = zipfile.ZipFile(f'cuts/447960604_s{s}.zip'); n = sorted(x for x in z.namelist() if x.endswith('.fits'))[0]
    h = fits.open(io.BytesIO(z.read(n))); d = h[1].data
    x, y = [float(v) for v in WCS(h[2].header).all_world2pix(RA, DE, 0)]
    return d['TIME'].astype(float), d['QUALITY'].astype(int), d['FLUX'].astype(float), x, y

def light_curve(s, r=1.0, at=None):
    """1-pixel soft aperture minus the median of the faint half of the outer pixels, quality 0, 30-min medians."""
    T, q, F, x, y = load(s); yy, xx = np.mgrid[:F.shape[1], :F.shape[2]]; d = np.hypot(xx - x, yy - y)
    med = np.nanmedian(F[q == 0], 0); far = d > 3.5; d = d if at is None else np.hypot(xx - at[1], yy - at[0]); bg = np.nanmedian(F[:, far & (med < np.nanpercentile(med[far], 50))], 1)
    ap = np.clip(r + .5 - d, 0, 1); f = np.nansum(F * ap, (1, 2)) - bg * ap.sum()
    ok = (q == 0) & np.isfinite(T) & np.isfinite(f) & (f > 0); T, f = T[ok], f[ok] / np.median(f[ok]); b = np.floor(T * 48)
    return np.array([[T[b == i].mean(), np.median(f[b == i])] for i in np.unique(b)])

def box(b, t, D=.24, W=.9):
    """Depth of a box of width D at t over a local parabola."""
    m = abs(b[:, 0] - t) < W; x, y = b[m, 0] - t, b[m, 1]; i = abs(x) < D / 2; o = abs(x) > D / 2 + .03
    if i.sum() < 6 or (o & (x < 0)).sum() < 8 or (o & (x > 0)).sum() < 4: return None
    M = np.c_[i * 1., np.ones(len(x)), x, x * x]; k = i | o
    for _ in range(3):
        c = np.linalg.lstsq(M[k], y[k], rcond=None)[0]; r = y - M @ c; k = (i | o) & (abs(r) < 4 * 1.48 * np.median(abs(r[k])))
    return -1e3 * c[0], 1e3 * r[k].std() * np.sqrt(np.linalg.inv(M[k].T @ M[k])[0, 0])

# limb-darkened transit: annuli of equal width in r, blocked arc from circle geometry (checked to < 0.05 ppt)
_e = np.sin(np.linspace(0, np.pi / 2, 401)); _r = .5 * (_e[1:] + _e[:-1]); _w = np.pi * (_e[1:]**2 - _e[:-1]**2); _m = np.sqrt(1 - _r**2)
_w = _w * (1 - .367 * (1 - _m) - .201 * (1 - _m)**2); _w = _w / _w.sum()      # published limb darkening
_zg = np.linspace(0, 1.4, 281)
def _col(k):
    z = np.maximum(_zg, 1e-6)[:, None]; return 1 - (_w * np.arccos(np.clip((_r**2 + z**2 - k * k) / (2 * _r * z), -1, 1)) / np.pi).sum(1)
def model(t, t0, k, b, v):
    g = _col(k); return np.mean([np.interp(np.hypot(b, v * (t + o - t0)), _zg, g, right=1.) for o in np.linspace(-1/96, 1/96, 7)], 0)
def t14(k, b, v): return 48 * np.sqrt(max((1 + k)**2 - b * b, 0)) / v

def fit(LC, ev, v=None, W=1.0):
    dat = []
    for s, t in ev:
        b = LC[s]; m = abs(b[:, 0] - t) < W; x, y = b[m, 0], b[m, 1]; dat.append((x, y, t, 1.48 * np.median(abs(np.diff(y))) / 2**.5))
    def res(p):
        out = []
        for (x, y, t, e), t0 in zip(dat, p[3:]):
            M = model(x, t0, p[0], p[1], v or p[2])[:, None] * np.c_[np.ones(len(x)), x - t, (x - t)**2]
            out.append((y - M @ np.linalg.lstsq(M, y, rcond=None)[0]) / e)
        return np.concatenate(out)
    t0 = [t for _, t in ev]; best = None
    for b0 in (.1, .5, .75):
        q = least_squares(res, [.1, b0, 7] + t0, bounds=([.02, 0, 2] + [t - .15 for t in t0], [.3, 1, 40] + [t + .15 for t in t0]), loss='soft_l1', x_scale=[.01, .1, 1] + [.01] * len(t0), diff_step=1e-4)
        if best is None or q.cost < best.cost: best = q
    return best.x, 2 * best.cost

def resample(LC, ev, p, rng):
    """Put the fitted transits onto real noise from the same sector, shifted by a random time (keeps correlated noise)."""
    out = {}
    for s, t in ev:
        b = LC[s].copy(); j = np.argmin(abs(b[:, 0] - t)); i = int(rng.integers(8, 60)) * rng.choice([-1, 1])
        md = model(b[:, 0], t, *p); r = b[:, 1] / md; sm = medfilt(r, 49); b[:, 1] = (sm + np.roll(r - sm, i)) * md; out[s] = b
    return out

def fits_():
    rng = np.random.default_rng(1); LC = {s: light_curve(s) for s in SECT}; lim = float(os.environ.get('SECONDS', 22)); K = []
    for nm, ev in (('109-day', A), ('second set', B)):
        p, c = fit(LC, ev); st = time.time(); P = []
        while time.time() - st < lim: q = fit(resample(LC, ev, p[:3], rng), ev)[0]; P.append(np.r_[q[0], t14(*q[:3]), q[3:]])
        e = 1.48 * np.median(abs(np.array(P) - np.median(P, 0)), 0); K.append((p[0], e[0]))
        print(f'{nm}: k {p[0]:.4f} +- {e[0]:.4f} (light of neighbours not removed)  b {p[1]:.2f}  T14 {t14(*p[:3]):.2f} +- {e[1]:.2f} h  resamples {len(P)}')
        print('   mid-times', [f'{a:.4f}+-{b:.4f}' for a, b in zip(p[3:], e[2:])])
        for x in ev: q = fit(LC, [x])[0]; print('   S%d alone: k %.4f T14 %.2f h tc %.4f' % (x[0], q[0], t14(*q[:3]), q[3]))
        if nm == 'second set':
            tc = p[3:]; et = e[2:]; oc = (tc[1] - tc[0] - 7 * (tc[2] - tc[0]) / 9) * 1440
            print('   311-day unit %.4f; middle dip is %.0f +- %.0f min late' % ((tc[2] - tc[0]) / 9, oc, 1440 * np.sqrt(et[1]**2 + (2/9 * et[0])**2 + (7/9 * et[2])**2)))
    r = K[1][0] / K[0][0]; print('radius ratio second/109-day %.3f +- %.3f -> %.2f Rjup for 0.83 Rjup' % (r, r * np.hypot(K[0][1] / K[0][0], K[1][1] / K[1][0]), .83 * r))
def scan():
    LC = {s: light_curve(s) for s in SECT}; R = []
    for s in SECT: R += [(s, t, *q) for t in np.arange(LC[s][0, 0], LC[s][-1, 0], .03) for q in [box(LC[s], t)] if q]
    R = np.array(R); print('scatter of all box depths %.2f ppt' % (1.48 * np.median(abs(R[:, 2] - np.median(R[:, 2])))))
    for sg, w in ((1, 'deepest dips'), (-1, 'strongest brightenings')):
        u = R.copy(); print(w)
        for _ in range(9): j = np.argmax(sg * u[:, 2]); print('  S%d %.2f  %.1f +- %.1f' % tuple(u[j])); u = u[~((u[:, 0] == u[j, 0]) & (abs(u[:, 1] - u[j, 1]) < .4))]
def aliases():
    LC = {s: light_curve(s) for s in SECT}; print('period; box depth at every other predicted time (ppt)')
    for k in range(1, 27):
        P = PB / k; L = []
        for n in range(-40 * k, 40 * k):
            t = B[0][1] + n * P
            if n % k == 0 and n // k in (0, 7, 9): continue
            for s in SECT:
                if LC[s][0, 0] < t < LC[s][-1, 0]: q = box(LC[s], t); L.append((s, t, q))
        g = [x for x in L if x[2]]; z = [(9.5 - x[2][0]) / np.hypot(x[2][1], .97) for x in g]
        print('P %.3f  missing-transit significance max %.1f sigma' % (P, max(z) if z else 0), ['S%d %.2f %s' % (s, t, '%.1f+-%.1f' % q if q else 'gap') for s, t, q in L][:6])
    rng = np.random.default_rng(0); d1, d2 = B[1][1] - B[0][1], B[2][1] - B[0][1]; tol = .044; hit = 0; N = 200000
    x = rng.uniform(d1 - 15, d1 + 15, N); ok = np.zeros(N, bool)
    for n in range(1, int(d2 / 51.9) + 1): P = d2 / n; ok |= abs((x + P / 2) % P - P / 2) < tol
    print('chance that a random middle dip fits any common period of 51.9 d or more within 63 min: %.2f%%' % (100 * ok.mean()))
def duration():
    LC = {s: light_curve(s) for s in SECT}; p, _ = fit(LC, B); T = t14(*p[:3]); sT = float(os.environ.get('SIGMA_T14', .31))
    for k in range(1, 10):
        P = PB / k; v = 2 * np.pi * AR / PA * (PA / P)**(1/3); m = t14(p[0], 0, v); print('P %.2f  longest possible %.2f h, observed %.2f h, excess %.1f sigma' % (P, m, T, (T - m) / np.hypot(sT, .027 * m)))
def images():
    for s, t in A + B:
        T, q, F, x, y = load(s); ok = (q == 0) & np.isfinite(T); i = ok & (abs(T - t) < .09); o = ok & (abs(T - t) > .18) & (abs(T - t) < .55)
        c = np.linalg.lstsq(np.c_[np.ones(o.sum()), T[o] - t], np.nan_to_num(F[o]).reshape(o.sum(), -1), rcond=None)[0][0].reshape(15, 15); D = c - np.nanmean(F[i], 0)
        yy, xx = np.mgrid[:15, :15]; near = np.hypot(xx - x, yy - y) < 2.2; D -= np.median(D[~near])
        g = least_squares(lambda p: (p[0] * np.exp(-((xx - p[1])**2 + (yy - p[2])**2) / 2 / p[3]**2) - D)[near], [D[near].max(), x, y, .8]).x
        print('S%d %.2f  peak/noise %.1f  offset from star %.1f arcsec' % (s, t, g[0] / D[~near].std(), 21 * np.hypot(g[1] - x, g[2] - y)))
def neighbours():
    """Same box depth centred on the bright local peaks 3 to 7 pixels from the star."""
    from scipy.ndimage import maximum_filter
    for s, t in A + B:
        T, q, F, x, y = load(s); med = np.nanmedian(F[q == 0], 0)
        pk = [p for p in np.argwhere(med == maximum_filter(med, 3)) if 3 < np.hypot(p[1] - x, p[0] - y) < 7 and 1 < p[0] < 13 and 1 < p[1] < 13 and med[p[0], p[1]] > np.percentile(med, 60)]
        print('S%d %.2f  star %.1f+-%.1f ppt | nearby peaks' % (s, t, *box(light_curve(s), t)), ['%.1f+-%.1f' % box(light_curve(s, at=p), t) for p in pk])
if __name__ == '__main__': dict(neighbours=neighbours, fetch=fetch, fits=fits_, scan=scan, aliases=aliases, duration=duration, images=images)[sys.argv[1]]()
