"""Figure: WISE W1/W2 2010 stack, NEOWISE reference, 2010-minus-reference difference; SINGS MIPS 24 um cutout
with the IRS SL2 slit footprints that covered the star (2006-02-01, frames 21 and 22) overlaid."""
import json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
RA, DEC = 169.553735, -32.828286; S = SkyCoord(RA, DEC, unit="deg")
st = np.load("data/wise_stamps.npz"); W = json.load(open("wise_diff_results.json")); M = json.load(open("mips24_results.json"))
IR = json.load(open("irs_slit_check.json"))
PIX = 1.375; N = st["W1_ref"].shape[0]; c = (N - 1) / 2; half = 45  # +-62"
fig, ax = plt.subplots(2, 4, figsize=(15, 7.6))
def show(a, img, title, sym=False):
    sub = img[int(c - half):int(c + half + 1), int(c - half):int(c + half + 1)]
    ext = [half * PIX, -half * PIX, -half * PIX, half * PIX]
    if sym:
        v = np.nanpercentile(abs(sub), 99); a.imshow(sub, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v, extent=ext)
    else:
        lo, hi = np.nanpercentile(sub, [1, 99.5]); a.imshow(sub, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, extent=ext)
    a.add_patch(Circle((0, 0), 3.0, fill=False, ec="lime" if not sym else "k", lw=1.5))
    a.set_title(title, fontsize=9); a.set_xlabel('dRA ["]'); a.set_ylabel('dDec ["]')
for row, b in enumerate((1, 2)):
    r = W[f"W{b}"]; d = r["diff_2010"]
    show(ax[row, 0], st[f"W{b}_2010"], f"W{b} 2010 stack ({r['n_frames_2010']} L1b frames)")
    show(ax[row, 1], st[f"W{b}_ref"], f"W{b} NEOWISE 2013.99-2023.43 ref ({r['n_frames_neowise']})")
    show(ax[row, 2], st[f"W{b}_2010_minus_ref"], f"W{b} 2010 - ref: {d['flux_uJy']:+.1f} uJy\n(emp. sigma {d['sigma_emp_uJy']:.1f} uJy; predicted {W['prediction'][f'W{b}']['linear_fade_uJy']:.1f}-{W['prediction'][f'W{b}']['no_fade_until_after_2010_uJy']:.1f})", sym=True)
# light curve panel
a = ax[0, 3]
for b, col in ((1, "C0"), (2, "C3")):
    v = W[f"W{b}"]["visits"]
    a.errorbar([x["year"] for x in v], [x["flux_uJy"] for x in v], yerr=[x["sigma_emp_uJy"] for x in v], fmt="o", color=col, ms=4, label=f"W{b} visit - ref")
a.axhline(0, color="k", lw=0.6); a.axvspan(2004.4, 2013.0, color="0.9", zorder=0, label="disappearance window")
yr = np.linspace(2004.43, 2014.2, 2); a.plot(yr, [9.45, 0], "C0--", lw=1, label="IRAC 3.6 fade (linear)")
a.set_xlabel("year"); a.set_ylabel("forced flux in difference [uJy]"); a.legend(fontsize=7); a.set_title("WISE per-visit forced photometry at the star", fontsize=9)
# MIPS 24
a = ax[1, 3]
f = "data/ngc3621_mips24_image_v5-0.fits"; img = fits.getdata(f).astype(float); w = WCS(fits.getheader(f)).celestial
x0, y0 = w.world_to_pixel(S); hp = 50
sub = img[int(y0) - hp:int(y0) + hp + 1, int(x0) - hp:int(x0) + hp + 1]
ps = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
# orientation: SINGS mosaic is north-up east-left (CDELT1<0, no rotation) -> extent in arcsec
ext = [(int(x0) - hp - x0 - 0.5) * -ps, (int(x0) + hp - x0 + 0.5) * -ps, (int(y0) - hp - y0 - 0.5) * ps, (int(y0) + hp - y0 + 0.5) * ps]
lo, hi = np.nanpercentile(sub, [1, 99.5]); a.imshow(sub, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, extent=ext)
a.add_patch(Circle((0, 0), 3.5, fill=False, ec="lime", lw=1.5))
for r in IR["rows"]:
    if r["slit"] == "Short-Lo_2nd" and r["which"] == "other" and r["inside"]:
        C = SkyCoord(r["ra"], r["dec"], unit="deg"); pa = np.radians(r["pa"]); L, Wd = 57 / 2, 3.6 / 2
        corners = []
        for sl, sw in ((L, Wd), (L, -Wd), (-L, -Wd), (-L, Wd)):
            # along-slit unit vector at PA (E of N): (east, north) = (sin pa, cos pa); perpendicular = (cos pa, -sin pa)
            e = sl * np.sin(pa) + sw * np.cos(pa); n = sl * np.cos(pa) - sw * np.sin(pa)
            P = C.spherical_offsets_by(e * u.arcsec, n * u.arcsec); dra, ddec = S.spherical_offsets_to(P)
            corners.append((dra.to(u.arcsec).value, ddec.to(u.arcsec).value))
        a.add_patch(Polygon(corners, fill=False, ec="orange", lw=1))
m = M["measurements"]["ngc3621_mips24_image_v5-0.fits"]
a.set_title(f"SINGS MIPS 24um 2004-06: {m['flux_uJy']:+.0f} +- {m['sigma_emp_uJy']:.0f} uJy (emp.)\norange = IRS SL2 slit, 2006-02-01 exp 21/22", fontsize=9)
a.set_xlabel('dRA ["] (E left)'); a.set_ylabel('dDec ["]')
fig.suptitle("HSC 44261340 (NGC 3621): WISE 2010 vs NEOWISE difference, MIPS 24 um progenitor limit", fontsize=11)
fig.tight_layout(); fig.savefig("wise_spitzer_hsc44261340.png", dpi=130)
print("saved")
