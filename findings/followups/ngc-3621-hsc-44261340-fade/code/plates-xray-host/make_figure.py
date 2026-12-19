"""Figure: DSS same-band differences (B 1957-1978, R 1957-1992) and Chandra ACIS-S 0.5-7 keV counts on
2024-04-21 (ObsID 29383) and 2026-06-05 (ObsID 31168), both after the fade. ObsID 9278 (2008) is not shown: its subarray misses the star, 60" fields centred on HSC 44261340.
Needs dss/diff_b.fits and dss/diff_r.fits (from dss_diff.py) and chandra/*.evt2.fits.gz.
Run: uv run --no-project -q --with astropy,numpy,matplotlib python make_figure.py"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
fig, ax = plt.subplots(1, 4, figsize=(13, 3.6), layout="constrained")
for a, (fn, lab) in zip(ax[:2], [("diff_b.fits", "DSS B: 1957 POSS-I O − 1978 SERC-J"),
                                 ("diff_r.fits", "DSS R: 1957 POSS-I E − 1992 AAO-SES")]):
    h = fits.open(HERE / "dss" / fn)[0]
    c = Cutout2D(h.data, T, 60 * u.arcsec, wcs=WCS(h.header))
    s = 1.4826 * np.median(np.abs(c.data - np.median(c.data)))
    a.imshow(c.data, origin="lower", cmap="gray", vmin=-4 * s, vmax=4 * s, extent=(30, -30, -30, 30))
    a.set_title(lab, fontsize=9)
for a, (obsid, lab) in zip(ax[2:], [("29383", "Chandra ACIS-S 2024-04-21 (15 ks)"), ("31168", "Chandra ACIS-S 2026-06-05 (43 ks)")]):
    fn = next((HERE / "chandra").glob(f"acisf{obsid}*_evt2.fits.gz"))
    h = fits.open(fn)["EVENTS"]
    hd, ev = h.header, h.data
    names = [hd[f"TTYPE{i}"].lower() for i in range(1, hd["TFIELDS"] + 1)]
    ix, iy = names.index("x") + 1, names.index("y") + 1
    cen = SkyCoord(hd[f"TCRVL{ix}"], hd[f"TCRVL{iy}"], unit="deg")
    lon, lat = cen.spherical_offsets_to(T)
    tx = hd[f"TCRPX{ix}"] + lon.deg / hd[f"TCDLT{ix}"]
    ty = hd[f"TCRPX{iy}"] + lat.deg / hd[f"TCDLT{iy}"]
    pix = abs(hd[f"TCDLT{ix}"]) * 3600
    e = ev["energy"]
    sel = (e > 500) & (e < 7000)
    dx, dy = -(ev["x"][sel] - tx) * pix, (ev["y"][sel] - ty) * pix  # east to the left
    img, _, _ = np.histogram2d(dy, dx, bins=120, range=[[-30, 30], [-30, 30]])
    a.imshow(img[:, ::-1], origin="lower", cmap="magma", vmin=0, vmax=3, extent=(30, -30, -30, 30))
    a.set_title(lab, fontsize=9)
for a in ax:
    a.plot([3, 7], [0, 0], color="#4fc3f7", lw=1.5); a.plot([-3, -7], [0, 0], color="#4fc3f7", lw=1.5)
    a.plot([0, 0], [3, 7], color="#4fc3f7", lw=1.5); a.plot([0, 0], [-3, -7], color="#4fc3f7", lw=1.5)
    a.set_xlabel("ΔRA (arcsec, east left)", fontsize=8); a.tick_params(labelsize=7)
ax[0].set_ylabel("ΔDec (arcsec)", fontsize=8)
fig.savefig(HERE / "figure.png", dpi=130)
print("wrote figure.png")
