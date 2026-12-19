"""z0MGS (Leroy et al. 2019) GALEX FUV/NUV at HSC 44261340: cross-check of the MAST-based value.

z0MGS maps (PGC34554 = NGC 3621): 7.5" Gaussian beam, 2.75" pixels, MJy/sr, plane-fit
background subtracted, Milky-Way extinction CORRECTED (header MWEXT, mag).
We compare with the MAST NGA_NGC3621 coadd (int - skybg) convolved to the same 7.5" beam
(Gaussian kernel sqrt(7.5^2 - FWHM_native^2), native FWHM 4.2" FUV / 5.3" NUV) and
reprojected to the z0MGS grid, then measure:
  * beam-averaged surface brightness at the star (mag/arcsec^2)
  * flux in r = 7.5" aperture (AB mag), MW extinction restored for z0MGS
  * the same aperture at random disk positions: robust slope/ratio z0MGS/MAST
  * point-source excess limit at 7.5" (aperture minus 11-19" annulus; sigma from random
    disk apertures of similar local brightness)
"""
import os, json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.convolution import Gaussian2DKernel, convolve_fft
from reproject import reproject_interp

HERE = os.path.dirname(os.path.abspath(__file__))
GD = os.path.join(HERE, "..", "data")
T = SkyCoord(169.553735, -32.828286, unit="deg")
GAL = SkyCoord(169.5688, -32.8140, unit="deg")
MU = 29.11
A = {"FUV": 0.57, "NUV": 0.58}
ZP = {"FUV": 18.82, "NUV": 20.08}
FW = {"FUV": 4.2, "NUV": 5.3}
LAM = {"FUV": 1528.0, "NUV": 2271.0}
rng = np.random.default_rng(3)

out = {}
for band, b, z in [("FUV", "fd", "fuv"), ("NUV", "nd", "nuv")]:
    hz = fits.open(os.path.join(HERE, "data", f"PGC34554_{z}_gauss7p5.fits"))[0]
    wz = WCS(hz.header); zimg = hz.data.astype(float)
    mwext = float(hz.header["MWEXT"])
    pixz = float(abs(wz.proj_plane_pixel_scales()[0].to_value(u.arcsec)))
    # z0MGS MJy/sr -> AB mag per pixel ; f_nu[Jy] = I[MJy/sr]*1e6*Omega_pix
    om = (pixz / 206265.0) ** 2
    z_jy = zimg * 1e6 * om * 10 ** (-0.4 * mwext)           # restore MW extinction
    # MAST coadd
    hi = fits.open(os.path.join(GD, f"NGA_NGC3621-{b}-int.fits.gz"))[0]
    sk = fits.getdata(os.path.join(GD, f"NGA_NGC3621-{b}-skybg.fits.gz"))
    wg = WCS(hi.header)
    x0, y0 = [int(v) for v in wg.world_to_pixel(GAL)]
    sl = (slice(y0 - 400, y0 + 400), slice(x0 - 400, x0 + 400))
    net = (hi.data - sk)[sl].astype(float)
    wsub = wg[sl]
    sig = np.sqrt(7.5 ** 2 - FW[band] ** 2) / 2.3548 / 1.5
    netc = convolve_fft(net, Gaussian2DKernel(sig), boundary="fill", fill_value=0, allow_huge=True)
    m_jy = netc * 10 ** (-0.4 * (ZP[band] - 8.90))           # cps/pix(1.5") -> Jy/pix
    m_rep, _ = reproject_interp((m_jy / (1.5 ** 2), wsub), wz, shape_out=zimg.shape)  # Jy/arcsec^2
    m_rep *= pixz ** 2                                       # Jy per z0MGS pixel
    yy, xx = np.indices(zimg.shape)

    def ap(img, c, r=7.5, rin=11.0, rout=19.0):
        x, y = [float(v) for v in wz.world_to_pixel(c)]
        d = np.hypot(xx - x, yy - y) * pixz
        a = d <= r; an = (d >= rin) & (d <= rout)
        return np.nansum(img[a]), np.nanmedian(img[an]) * a.sum(), np.interp(0, [0], [0])

    tz, tz_bg, _ = ap(z_jy, T); tm, tm_bg, _ = ap(m_rep, T)
    xt, yt = [float(v) for v in wz.world_to_pixel(T)]
    sbz = float(np.interp(0, [0], [0]))
    from scipy.ndimage import map_coordinates
    pz = map_coordinates(z_jy, [[yt], [xt]], order=1)[0] / pixz ** 2
    pm = map_coordinates(m_rep, [[yt], [xt]], order=1)[0] / pixz ** 2
    # comparisons
    cz, cm, czb = [], [], []
    while len(cz) < 300:
        r = rng.uniform(20, 180); th = rng.uniform(0, 2 * np.pi)
        c = GAL.spherical_offsets_by(r * np.cos(th) * u.arcsec, r * np.sin(th) * u.arcsec)
        if c.separation(T).arcsec < 15: continue
        a1, b1, _ = ap(z_jy, c); a2, _, _ = ap(m_rep, c)
        cz.append(a1); czb.append(b1); cm.append(a2)
    cz, cm, czb = map(np.array, (cz, cm, czb))
    ok = (cm > 0.3 * tm) & (cm < 3 * tm)
    ratio = float(np.median(cz[ok] / cm[ok]))
    slope, offs = np.polyfit(cm, cz, 1)   # z0MGS = slope*MAST + offset (Jy per 7.5" aperture)
    offs_sb = offs / (np.pi * 7.5 ** 2)    # Jy/arcsec^2
    exc = tz - tz_bg
    cexc = cz - czb
    sel = (czb > 0.5 * tz_bg) & (czb < 2 * tz_bg)
    s_conf = 1.4826 * np.median(np.abs(cexc[sel] - np.median(cexc[sel])))
    lim = (max(exc, 0) + 3 * s_conf) / 0.9375   # Gaussian EE within r = FWHM
    mag = lambda jy: float(-2.5 * np.log10(jy / 3631.0)) if jy > 0 else None
    out[band] = dict(
        z0mgs_MWEXT_applied_mag=mwext, our_A=A[band],
        z0mgs_ap7p5_mag_AB_noMWcorr=mag(tz), mast_conv7p5_ap7p5_mag_AB=mag(tm),
        diff_mag_z0mgs_minus_mast=(mag(tz) - mag(tm)),
        z0mgs_over_mast_ratio_disk_median=ratio, fit_slope=float(slope), fit_offset_frac_of_star_ap=float(offs / tm),
        fit_offset_sb_mag_arcsec2=mag(offs_sb) if offs_sb > 0 else -1 * (mag(-offs_sb) or 0),
        z0mgs_sb_at_star_mag_arcsec2=mag(pz), mast_sb_at_star_7p5beam_mag_arcsec2=mag(pm),
        z0mgs_excess_over_annulus_mag=mag(exc), z0mgs_excess_sigma=float(exc / s_conf),
        z0mgs_point_3sig_limit_mag_AB=mag(lim),
        z0mgs_point_3sig_limit_absmag=mag(lim) - MU - A[band],
        n_comp=int(sel.sum()))
    print(band, json.dumps(out[band], indent=1))
json.dump(out, open(os.path.join(HERE, "z0mgs_results.json"), "w"), indent=1)
