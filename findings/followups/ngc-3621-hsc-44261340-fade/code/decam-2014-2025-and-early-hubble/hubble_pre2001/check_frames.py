"""Two checks on the closest pre-2001 Hubble data.
1. GO 5446 WFPC2 F606W snapshot, 1994-08-17 (u29r1i01t, u29r1i02t; c0m files from MAST): where the star falls relative
   to each of the four chips, in pixels (negative = inside the chip, positive = outside, distance to the nearest edge).
2. GO 8816 WFPC2 UV frames, 2001-04-27 (HAP drizzled products from eHST): target name, image type, flux calibration
   and pixel statistics, which show these are Earth-flat calibrations rather than sky images."""
import glob, warnings, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings("ignore")
RA, DEC = 169.553735, -32.828286
for f in sorted(glob.glob("data/u29r1i0*t_c0m.fits")):
    hd = fits.open(f)
    print(f.split("/")[-1], hd[0].header.get("DATE-OBS"), hd[0].header.get("FILTNAM1"), "exptime", hd[0].header.get("EXPTIME"))
    for i in range(1, len(hd)):
        H = hd[i].header
        if "CRVAL1" not in H: continue
        x, y = WCS(H).all_world2pix(RA, DEC, 1)
        nx, ny = H["NAXIS1"], H["NAXIS2"]
        out = max(1 - x, x - nx, 1 - y, y - ny)   # >0: pixels outside the nearest edge
        print("   chip %s: star at x=%.0f y=%.0f -> %s %.0f px" % (H.get("DETECTOR", i), x, y, "OUTSIDE by" if out > 0 else "inside, margin", abs(out)))
for f in sorted(glob.glob("uv2001/**/*8816*_drz.fits*", recursive=True)):
    hd = fits.open(f); H0 = hd[0].header; d = hd[1].data.astype(float); H = hd[1].header
    g = d[np.isfinite(d) & (d != 0)]; med = np.median(g); mad = 1.4826*np.median(np.abs(g - med))
    print(f.replace("\\", "/").split("/")[-1], "TARGNAME=%s IMAGETYP=%s EXPTIME=%s PHOTFLAM=%s" % (H0.get("TARGNAME"), H0.get("IMAGETYP"), H0.get("EXPTIME"),
          H.get("PHOTFLAM", H0.get("PHOTFLAM"))), "median=%.4g robust_sigma=%.3g frac>8sigma=%.2e" % (med, mad, np.mean(g > med + 8*mad)))
