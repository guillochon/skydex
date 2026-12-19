"""Point-source catalogue of the 2003 HST/ACS F435W/F555W/F814W images within 13" of the target, used to calibrate
the ground-based scene fits on constant field stars (AB mags, r=0.12" aperture + fixed aperture correction)."""
import numpy as np, warnings, os
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from astropy.stats import sigma_clipped_stats
import scene_fit as sf
warnings.filterwarnings("ignore")
RA, DEC = sf.RA, sf.DEC
imgs = {b: sf.load_hst(b) for b in ("F435W", "F555W", "F814W")}
img, w, _ = imgs["F814W"]
tx, ty = w.world_to_pixel_values(RA, DEC)
R = 13/0.04
y0, x0 = int(ty - R), int(tx - R)
sub = img[y0:int(ty + R), x0:int(tx + R)]
_, med, std = sigma_clipped_stats(sub)
src = DAOStarFinder(fwhm=2.5, threshold=5*std, sharplo=0.4, sharphi=1.0, roundlo=-0.5, roundhi=0.5)(sub - med)
x = src["xcentroid"] + x0; y = src["ycentroid"] + y0
ra, dec = w.pixel_to_world_values(x, y)
t = Table(dict(ra=ra, dec=dec))
for b, (im, wb, _) in imgs.items():
    px, py = wb.world_to_pixel_values(ra, dec)
    ap = CircularAperture(np.transpose([px, py]), r=3.0); an = CircularAnnulus(np.transpose([px, py]), r_in=5, r_out=8)
    p = aperture_photometry(im, ap); bg = aperture_photometry(im, an)
    flux = (p["aperture_sum"] - bg["aperture_sum"]/an.area*ap.area) / {"F435W": 0.80, "F555W": 0.80, "F814W": 0.77}[b]  # approx. EE(0.12")
    t[b] = 23.9 - 2.5*np.log10(np.clip(flux, 1e-4, None))   # uJy -> AB
t["sep"] = 3600*np.hypot((t["ra"] - RA)*np.cos(np.radians(DEC)), t["dec"] - DEC)
# nearest-neighbour distance and flux ratio (isolation)
xy = np.transpose([x, y]); d = np.hypot(*(xy[:, None] - xy[None]).transpose(2, 0, 1)); np.fill_diagonal(d, 1e9)
t["nn_arcsec"] = d.min(1)*0.04
t.write("hst2003_catalog_13arcsec.csv", overwrite=True)
k = np.argmin(t["sep"]); print("target match:", t[k]["sep"], t[k]["F555W"], t[k]["F814W"])
print(len(t), "sources; F814W<24:", (t["F814W"] < 24).sum())
