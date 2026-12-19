"""Herschel PACS 70/100/160 um (KINGFISH, obsids 1342212630-33, operational day 611 = 2011-01-08, inside the
2004.4-2013.0 window) at HSC 44261340.
Downloads the Scanamorphos v16.9 maps from IRSA. Point-source photometry: aperture r = 6/7/12" (70/100/160),
sky annulus 20-30", aperture correction from the PACS encircled-energy fractions (0.69/0.71/0.68 at those radii,
approximately). Noise: same measurement at 300 random positions 12-40" from the star (local disk and confusion).
Compares with the 70 um fluxes of the two illustrative dust models in the multiband-fade-and-dust-models follow-up
(its sed.py, reimplemented here). Run: uv run --no-project -q --with astropy,photutils,numpy,requests,scipy python pacs_limits.py"""
import json
from pathlib import Path
import numpy as np, requests
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from scipy.constants import h, c, k, sigma, parsec
from scipy.optimize import brentq
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
NUC = SkyCoord(169.5687958, -32.8138147, unit="deg")
URL = "https://irsa.ipac.caltech.edu/data/Herschel/KINGFISH/galaxies/NGC3621/PACS/NGC3621_scanamorphos_v16.9_pacs{}_0.fits"
RAP = {70: 6.0, 100: 7.0, 160: 12.0}
EEF = {70: 0.69, 100: 0.71, 160: 0.68}
D = 6.64e6 * parsec; LSUN = 3.828e26
def bb(lam, Tk, lum=1):  # microJy, as in the follow-up's sed.py
    nu = c / (np.array(lam) * 1e-6)
    return lum * LSUN / (4 * np.pi * D**2) * np.pi * 2 * h * nu**3 / c**2 / np.expm1(h * nu / (k * Tk)) / (sigma * Tk**4) * 1e32
Ts = brentq(lambda t: bb(7.7, t) / bb(21.0, t) - 8.2 / 24.2, 50, 2000); Ls = 24.2 / bb(21, Ts)
pred = {"single_297K_uJy": float(bb(70, Ts, Ls)), "warm_plus_60K_uJy": float(bb(70, 313.60859, 8748.95) + bb(70, 60, 30251.05))}
print("model 70 um predictions (uJy):", pred)
out = dict(models_70um_uJy=pred, bands={})
for b in (70, 100, 160):
    fn = HERE / f"pacs{b}.fits"
    if not fn.exists():
        r = requests.get(URL.format(b), timeout=300); r.raise_for_status(); fn.write_bytes(r.content)
    hd = fits.open(fn)[0]
    img = hd.data[0].astype(float)  # plane 0 = signal (planes: signal, error, weight, ...)
    w = WCS(hd.header).celestial
    bunit = hd.header.get("BUNIT", "")
    pix = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
    def phot(c):
        x, y = w.world_to_pixel(c)
        pos = np.c_[np.atleast_1d(x), np.atleast_1d(y)]
        ap = CircularAperture(pos, RAP[b] / pix); an = CircularAnnulus(pos, 20 / pix, 30 / pix)
        s = np.asarray(aperture_photometry(np.nan_to_num(img), ap)["aperture_sum"], float)
        bg = np.array([np.nanmedian(m.multiply(img)[m.data > 0]) for m in an.to_mask()])
        f = s - bg * ap.area
        if "pix" not in bunit.lower():  # Jy/beam maps would need the beam area; Scanamorphos maps are Jy/pixel
            raise SystemExit(f"unexpected BUNIT {bunit}")
        return f / EEF[b] * 1e3  # mJy, point source
    rng = np.random.default_rng(5)
    pts = []
    while len(pts) < 300:
        p = T.directional_offset_by(rng.uniform(0, 2 * np.pi) * u.rad, rng.uniform(12, 40) * u.arcsec)
        pts.append(p)
    rnd = phot(SkyCoord([p.ra for p in pts], [p.dec for p in pts]))
    sd = 1.4826 * np.median(np.abs(rnd - np.median(rnd)))
    ft = float(phot(T)[0]) - float(np.median(rnd))
    rec = dict(bunit=bunit, pixel_arcsec=round(pix, 2), aperture_arcsec=RAP[b], target_minus_local_median_mJy=round(ft, 2),
               local_sigma_mJy=round(float(sd), 2), snr=round(ft / sd, 2), limit3_mJy=round(max(ft, 0) + 3 * sd, 2),
               obsids=[hd.header.get("OBSID001"), hd.header.get("OBSID002")], date_obs="2011-01-08")  # HSA log: OD 611, MJD 55575.69
    out["bands"][b] = rec
    print(b, rec)
r70 = out["bands"][70]["limit3_mJy"] * 1e3
nu70 = c / 70e-6
out["nuLnu_70um_limit_erg_s"] = float(f"{r70 * 1e-29 * nu70 * 4 * np.pi * (D * 100) ** 2:.2e}")
print("nuLnu(70um) 3-sigma limit:", out["nuLnu_70um_limit_erg_s"], "erg/s")
out["limit_over_models_70um"] = {k: round(r70 / v, 1) for k, v in pred.items()}
print("70 um 3-sigma limit / model prediction:", out["limit_over_models_70um"])
(HERE / "pacs_limits.json").write_text(json.dumps(out, indent=1))
