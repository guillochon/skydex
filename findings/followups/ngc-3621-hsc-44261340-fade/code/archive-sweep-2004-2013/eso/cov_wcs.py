"""Check whether the target falls on each raw frame's detector using the header WCS. usage: cov_wcs.py files..."""
import sys, warnings
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings("ignore")
RA, DEC = 169.553735, -32.828286
for f in sys.argv[1:]:
    with fits.open(f) as h:
        for k, e in enumerate(h):
            if e.header.get("NAXIS", 0) != 2: continue
            hd = e.header if "CRVAL1" in e.header else h[0].header + e.header
            try: w = WCS(hd)
            except Exception as ex: print(f, k, "nowcs", ex); continue
            x, y = w.all_world2pix(RA, DEC, 0)
            nx, ny = e.header["NAXIS1"], e.header["NAXIS2"]
            print(f.split("/")[-1], k, h[0].header.get("HIERARCH ESO DET CHIP1 ID", e.header.get("EXTNAME", "")), h[0].header.get("HIERARCH ESO INS FILT1 NAME", ""),
                  h[0].header.get("EXPTIME"), "x=%.1f y=%.1f nx=%d ny=%d" % (x, y, nx, ny), "ON" if (0 <= x < nx and 0 <= y < ny) else "off")
