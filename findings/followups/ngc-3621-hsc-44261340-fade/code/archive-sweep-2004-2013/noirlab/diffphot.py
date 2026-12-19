"""PSF-matched image subtraction (delta-function-basis kernel, least squares) and forced PSF photometry
at the target with empirical (random-position) noise. Images must share one pixel grid and be background-subtracted."""
import numpy as np
from scipy import ndimage
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder

def star_list(img, nsig=20, nmax=60, edge=30, iso=12):
    _, _, sd = sigma_clipped_stats(img[np.isfinite(img)])
    s = DAOStarFinder(fwhm=4.0, threshold=nsig * sd, roundlo=-0.4, roundhi=0.4, sharplo=0.3)(np.nan_to_num(img))
    if s is None: return np.zeros((0, 2)), sd
    xy = np.c_[np.array(s['xcentroid']), np.array(s['ycentroid'])]; pk = np.array(s['peak'])
    ny, nx = img.shape
    ok = (xy[:, 0] > edge) & (xy[:, 0] < nx - edge) & (xy[:, 1] > edge) & (xy[:, 1] < ny - edge)
    # isolation
    d = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1)); np.fill_diagonal(d, 1e9)
    ok &= d.min(1) > iso
    o = np.argsort(-pk[ok]); return xy[ok][o][:nmax], sd

def fwhm_pix(img, xy, r=8):
    fw = []
    for x, y in xy:
        xi, yi = int(round(x)), int(round(y)); c = img[yi - r:yi + r + 1, xi - r:xi + r + 1]
        if c.shape != (2 * r + 1, 2 * r + 1) or not np.isfinite(c).all(): continue
        c = c - np.median(img[yi - 2*r:yi + 2*r + 1, xi - 2*r:xi + 2*r + 1][np.isfinite(img[yi - 2*r:yi + 2*r + 1, xi - 2*r:xi + 2*r + 1])])
        pk = c.max()
        if pk <= 0: continue
        fw.append(2 * np.sqrt((c > pk / 2).sum() / np.pi))
    return float(np.median(fw)) if fw else np.nan

def build_psf(img, xy, r=10, sat=None):
    st = []
    for x, y in xy:
        xi, yi = int(round(x)), int(round(y))
        c = img[yi - r - 2:yi + r + 3, xi - r - 2:xi + r + 3]
        if c.shape != (2 * r + 5, 2 * r + 5) or not np.isfinite(c).all(): continue
        if sat is not None and c.max() > sat: continue
        c = ndimage.shift(c, (yi - y, xi - x), order=3)[2:-2, 2:-2]
        yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
        c = c - np.median(c[np.hypot(xx, yy) > r - 2])
        f = c[np.hypot(xx, yy) <= r].sum()
        if f > 0: st.append(c / f)
    p = np.median(st, 0); yy, xx = np.mgrid[-r:r + 1, -r:r + 1]; p[np.hypot(xx, yy) > r] = 0
    return p / p.sum(), len(st)

def fit_kernel(sharp, broad, region, mask, kr=7, nsamp=60000, seed=1):
    """Find K (2kr+1)^2 and constant b with broad ≈ K*sharp + b over region (slices) excluding mask."""
    rng = np.random.default_rng(seed)
    s = sharp[region]; t = broad[region]; m = mask[region]
    ny, nx = s.shape
    good = np.isfinite(t) & ~m
    sp = np.pad(np.nan_to_num(s), kr)
    nanpad = np.pad(~np.isfinite(s), kr, constant_values=True)
    nanmax = ndimage.maximum_filter(nanpad.astype(np.uint8), size=2 * kr + 1)[kr:-kr, kr:-kr].astype(bool)
    good &= ~nanmax
    good[:kr] = good[-kr:] = False; good[:, :kr] = good[:, -kr:] = False
    # sample pixels weighted towards stars (where sharp is bright) + uniform
    yy, xx = np.nonzero(good)
    w = np.abs(s[yy, xx]); w = w / w.sum() * 0.5 + 0.5 / len(w)
    sel = rng.choice(len(yy), size=min(nsamp, len(yy)), replace=False, p=w)
    yy, xx = yy[sel], xx[sel]
    offs = [(dy, dx) for dy in range(-kr, kr + 1) for dx in range(-kr, kr + 1)]
    A = np.empty((len(yy), len(offs) + 1))
    for j, (dy, dx) in enumerate(offs): A[:, j] = sp[yy + kr - dy, xx + kr - dx]
    A[:, -1] = 1.0
    b = t[yy, xx]
    for it in range(3):
        lam = 1e-3 * np.median(np.sum(A[:, :-1] ** 2, 0))
        AtA = A.T @ A; AtA[np.arange(len(offs)), np.arange(len(offs))] += lam
        coef = np.linalg.solve(AtA, A.T @ b)
        res = b - A @ coef; sd = 1.4826 * np.median(np.abs(res - np.median(res)))
        keep = np.abs(res) < 5 * sd
        A, b = A[keep], b[keep]
    K = coef[:-1].reshape(2 * kr + 1, 2 * kr + 1)
    return K, coef[-1]

def subtract(sci, ref, region, mask, kr=7, xy=None, normalize=False):
    """Returns diff in REF flux units, the PSF-defining image (the broader one, in ref units), and info.
    xy: optional list of known isolated star positions (e.g. Gaia) used to compare FWHMs."""
    if xy is None:
        xs, _ = star_list(sci); xr, _ = star_list(ref)
    else:
        xs = xr = xy
    fs, fr = fwhm_pix(sci, xs), fwhm_pix(ref, xr)
    if fs <= fr:   # sci sharper: convolve sci to match ref
        K, b = fit_kernel(sci, ref, region, mask, kr)
        ks_fit = K.sum()
        if normalize: K = K / K.sum()
        conv = ndimage.convolve(np.nan_to_num(sci), K, mode='constant') + b
        conv[~np.isfinite(sci)] = np.nan
        diff = conv - ref; broad = ref; scale = K.sum()   # sci->ref flux scale
    else:          # ref sharper: convolve ref to match sci, then rescale diff to ref units
        K, b = fit_kernel(ref, sci, region, mask, kr)
        ks_fit = K.sum()
        if normalize: K = K / K.sum()
        conv = ndimage.convolve(np.nan_to_num(ref), K, mode='constant') + b
        conv[~np.isfinite(ref)] = np.nan
        diff = (sci - conv) / K.sum(); broad = conv / K.sum(); scale = 1 / K.sum()
    return diff, broad, dict(kernel_sum_fitted=float(ks_fit), normalized=normalize, fwhm_sci_pix=fs, fwhm_ref_pix=fr, kernel_sum=float(K.sum()), sci_to_ref_scale=float(scale), conv='sci' if fs <= fr else 'ref')

def forced(diff, psf, x, y, rbg=None):
    """Weighted PSF flux at (x,y) with local constant background fitted simultaneously."""
    r = psf.shape[0] // 2
    xi, yi = int(round(x)), int(round(y))
    p = ndimage.shift(np.pad(psf, 2), (y - yi, x - xi), order=3)[2:-2, 2:-2]
    c = diff[yi - r:yi + r + 1, xi - r:xi + r + 1]
    if c.shape != p.shape or not np.isfinite(c).all(): return np.nan
    A = np.c_[p.ravel(), np.ones(p.size)]
    return float(np.linalg.lstsq(A, c.ravel(), rcond=None)[0][0])

def empirical_sigma(diff, psf, x0, y0, rmin, rmax, n=600, seed=2, exclude=None):
    rng = np.random.default_rng(seed); f = []
    tries = 0
    while len(f) < n and tries < 20 * n:
        tries += 1
        r = np.sqrt(rng.uniform(rmin ** 2, rmax ** 2)); t = rng.uniform(0, 2 * np.pi)
        x, y = x0 + r * np.cos(t), y0 + r * np.sin(t)
        v = forced(diff, psf, x, y)
        if np.isfinite(v): f.append(v)
    f = np.array(f)
    return float(1.4826 * np.median(np.abs(f - np.median(f)))), float(np.median(f)), len(f)
