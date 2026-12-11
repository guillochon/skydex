"""Photometric zero point (Gaia G, no colour term) and 5-sigma PSF depth of the reduced Mosaic-II frames."""
import json, sys, os, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import astrom, mosaic_measure as M
res = json.load(open(sys.argv[1]))
for r in res:
    z = np.load(f"{sys.argv[2]}/{r['frame']}_red.npz"); img = z["img"].astype(float); h = json.loads(str(z["hdr"]))
    p2s = M.approx_wcs(h)
    xs, ys, s = astrom.detect(img, fwhm=2.5, max_peak=40000)
    g = astrom.gaia(r["pred_ra"], r["pred_dec"], 0.25)
    gra, gdec, _ = astrom.gaia_at(g, 2009.48)
    zps = []
    sig = None
    for x, y in zip(xs, ys):
        f = astrom.fit_psf(img, x, y, 5)
        if f and f["snr"] > 30 and 0.8 < f["sigma"] < 2.0 and f["amp"] < 30000:
            ra, dec = np.ravel(p2s(f["x"], f["y"]))
            zps.append((ra, dec, f["flux"], f["sigma"]))
    zps = np.array(zps)
    # match to Gaia after a rotation + offset search (the approximate WCS lacks its TNX terms)
    xi, eta = astrom.tangent(zps[:, 0], zps[:, 1], r["pred_ra"], r["pred_dec"])
    gxi, geta = astrom.tangent(gra, gdec, r["pred_ra"], r["pred_dec"])
    from scipy.spatial import cKDTree
    t = cKDTree(np.c_[gxi, geta])
    best = None
    for ang in np.arange(-4, 4.01, 0.25):
        c, sn = math.cos(math.radians(ang)), math.sin(math.radians(ang))
        X, Y = c * xi - sn * eta, sn * xi + c * eta
        dxs = (gxi[None, :] - X[:, None]).ravel(); dys = (geta[None, :] - Y[:, None]).ravel()
        m = (abs(dxs) < 240) & (abs(dys) < 240)
        H, xe, ye = np.histogram2d(dxs[m], dys[m], bins=240, range=[[-240, 240], [-240, 240]])
        i, j = np.unravel_index(H.argmax(), H.shape)
        if best is None or H.max() > best[0]:
            best = (H.max(), X + xe[i] + 1, Y + ye[j] + 1)
    d, j = t.query(np.c_[best[1], best[2]], distance_upper_bound=2.0)
    ok = np.isfinite(d)
    G = g["phot_g_mean_mag"][j[ok]]; br = g["bp_rp"][j[ok]]
    zp = G + 2.5 * np.log10(zps[ok, 2])
    sel = (G > 15) & (G < 19) & np.isfinite(br)
    zp0 = float(np.median(zp[sel])); zsc = float(1.4826 * np.median(np.abs(zp[sel] - zp0)))
    s_ = float(np.median(zps[:, 3]))
    flux_err = 2 * math.pi * s_ * s_ * r["forced"]["amp_err"]
    depth5 = zp0 - 2.5 * math.log10(5 * flux_err)
    print(r["frame"], r["utc_mid"], f"zp(G) {zp0:.2f} +- {zsc:.2f} (n {sel.sum()})  5-sigma PSF depth G {depth5:.2f}",
          f" forced flux -> mag {zp0 - 2.5*math.log10(max(r['forced']['flux'],1e-9)):.2f}")
