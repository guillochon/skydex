"""Part B: MIPS 24 um (SINGS, 2004-06-21/23) forced aperture photometry at HSC 44261340, with empirical disk noise.
Aperture r=3.5", sky annulus 6-8", aperture correction 2.78 (MIPS Instrument Handbook point-source table).
Empirical noise: same measurement at random positions inside the disk whose local sky (annulus median) is within
x0.5-x2 of the star's, excluding <12" from the star. Also repeated on each SSC pbcd AOR mosaic (2004-06-21, -23).
Model: single 297 K blackbody through the JWST/MIRI 2024 points (8.2 uJy @7.7, 24 uJy @21) -> F(24um)."""
import numpy as np, json, psutil
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
from photutils.aperture import SkyCircularAperture, SkyCircularAnnulus, aperture_photometry, ApertureStats
import astropy.units as u
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
S = SkyCoord(169.553735, -32.828286, unit="deg"); NUC = SkyCoord(169.56875, -32.8141667, unit="deg")
APCOR = 2.78; R, R1, R2 = 3.5, 6.0, 8.0
rng = np.random.default_rng(1)
def phot(img, w, pos):
    ap = SkyCircularAperture(pos, R * u.arcsec).to_pixel(w); an = SkyCircularAnnulus(pos, R1 * u.arcsec, R2 * u.arcsec).to_pixel(w)
    st = ApertureStats(img, an, sigma_clip=None)
    sky = np.asarray(st.median)
    t = aperture_photometry(img, ap)
    pixsr = (abs(w.proj_plane_pixel_scales()[0].to(u.rad).value)) ** 2
    raw = (np.asarray(t["aperture_sum"]) - sky * np.asarray(ap.area)) * pixsr * 1e12  # MJy/sr*sr -> uJy
    return raw * APCOR, sky
def run(f):
    img = fits.getdata(f).astype(float); img = img[0] if img.ndim == 3 else img
    w = WCS(fits.getheader(f)).celestial
    gbg = float(sigma_clipped_stats(img[np.isfinite(img)], sigma=3, maxiters=10)[1])  # global (zodi) level, ~0 for SINGS
    fs, sky = phot(img, w, S); fs, sky = float(fs[0] if np.ndim(fs) else fs), float(sky[0] if np.ndim(sky) else sky) - gbg
    # random disk positions: within 3.5' of nucleus (NGC 3621 disk ~ 12'x7'), finite data
    n = 6000
    r = 210 * np.sqrt(rng.random(n)); th = 2 * np.pi * rng.random(n)
    pos = NUC.spherical_offsets_by(r * np.cos(th) * u.arcsec, r * np.sin(th) * u.arcsec)
    pos = pos[pos.separation(S).arcsec > 12]
    x, y = w.world_to_pixel(pos); ok = (x > 10) & (y > 10) & (x < img.shape[1] - 10) & (y < img.shape[0] - 10)
    pos = pos[ok]
    fl, sk = phot(img, w, pos); sk = sk - gbg
    good = np.isfinite(fl) & (sk > 0.5 * sky) & (sk < 2 * sky)
    fl = fl[good]
    med, sig = np.median(fl), 1.4826 * np.median(abs(fl - np.median(fl)))
    pct = float((fl < fs).mean() * 100)
    return dict(file=f.split("/")[-1], flux_uJy=round(fs, 1), local_galaxy_bg_MJysr=round(sky, 3), global_bg_MJysr=round(gbg, 3), n_random=int(good.sum()),
                random_median_uJy=round(float(med), 1), sigma_emp_uJy=round(float(sig), 1),
                star_percentile=round(pct, 1), snr=round((fs - med) / sig, 2),
                limit3sig_uJy=round(float(max(fs - med, 0) + 3 * sig), 1)), (img, w, fl)
out = {}
for f in ("data/ngc3621_mips24_image_v5-0.fits", "data/SPITZER_M1_5560320_0000_9_E6437975_maic.fits", "data/SPITZER_M1_5560576_0000_9_E6438513_maic.fits"):
    out[f.split("/")[-1]], _ = run(f); print(out[f.split("/")[-1]])
# blackbody model
h, c, k = 6.62607e-34, 2.99792e8, 1.380649e-23
bb = lambda lam_um, T: (c / (lam_um * 1e-6)) ** 3 / np.expm1(h * c / (lam_um * 1e-6 * k * T))
T = 297.0
A = np.sum(np.array([8.2, 24.0]) * bb(np.array([7.7, 21.0]), T)) / np.sum(bb(np.array([7.7, 21.0]), T) ** 2)
pred = {lam: round(float(A * bb(lam, T)), 2) for lam in (3.6, 4.5, 7.7, 21.0, 23.7, 24.0)}
# photosphere Rayleigh-Jeans scaling of the 2004 3.6um fading component (9.45 uJy) to 24um
rj = 9.45 * (3.6 / 23.7) ** 2
d = 6.64 * 3.0857e22
lim = out["ngc3621_mips24_image_v5-0.fits"]["limit3sig_uJy"]
nuLnu = lambda fuJy, lam: 4 * np.pi * d ** 2 * fuJy * 1e-32 * c / (lam * 1e-6) / 3.828e26
res = dict(method=__doc__, measurements=out, bb297_through_MIRI_2024_uJy=pred,
           bb_check_7p7_21=[pred[7.7], pred[21.0]],
           photosphere_RJ_24um_from_2004_3p6_fade_uJy=round(rj, 2),
           limit3sig_SINGS_uJy=lim, limit3sig_nuLnu_Lsun=round(float(nuLnu(lim, 23.7)), 0),
           bb297_2024_nuLnu24_Lsun=round(float(nuLnu(pred[23.7], 23.7)), 0),
           limit_over_bb297_prediction=round(lim / pred[23.7], 1))
print(json.dumps({k: v for k, v in res.items() if k != "method"}, indent=1))
json.dump(res, open("mips24_results.json", "w"), indent=1)
