"""Figure: Herschel PACS 70/100/160 um (KINGFISH, 2011-01-08) 90" fields around HSC 44261340, north up, east left.
Run after pacs_limits.py: uv run --no-project -q --with astropy,numpy,matplotlib python pacs_figure.py"""
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
FWHM = {70: 5.6, 100: 6.8, 160: 11.4}
fig, ax = plt.subplots(1, 3, figsize=(10, 3.6), layout="constrained")
for a, b in zip(ax, (70, 100, 160)):
    h = fits.open(HERE / f"pacs{b}.fits")[0]
    c = Cutout2D(h.data[0], T, 90 * u.arcsec, wcs=WCS(h.header).celestial)
    lo, hi = np.nanpercentile(c.data, [1, 99.5])
    a.imshow(c.data, origin="lower", cmap="inferno", vmin=lo, vmax=hi, extent=(45, -45, -45, 45))
    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        a.plot([dx * 5, dx * 11], [dy * 5, dy * 11], color="#4fc3f7", lw=1.5)
    a.add_patch(plt.Circle((-35, -35), FWHM[b] / 2, color="white", fill=False))
    a.set_title(f"PACS {b} μm · 2011-01-08", fontsize=9)
    a.set_xlabel("ΔRA (arcsec, east left)", fontsize=8); a.tick_params(labelsize=7)
ax[0].set_ylabel("ΔDec (arcsec)", fontsize=8)
fig.savefig(HERE / "pacs_figure.png", dpi=120)
print("wrote pacs_figure.png")
