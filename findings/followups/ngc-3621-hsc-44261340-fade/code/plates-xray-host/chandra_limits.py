"""Chandra ACIS counts and upper limits at HSC 44261340 (NGC 3621) from the archival level-2 event files
(ObsIDs 9278 [2008-03-06], 29383/29384 [2024, SN 2024ggi], 31168 [2026, SN 2024ggi]).
ObsID 9278 used a 128-row subarray (chip rows 449-576) and the star falls at chip row ~604 (chandra_coverage.py),
so it was never on exposed pixels: that observation gives no limit and is flagged on_exposed_area = false. Files: chandra/acisf*_evt2.fits.gz from the CXC FTP (byobsid/<last digit>/<obsid>/primary).

Per observation: off-axis angle from RA_PNT/DEC_PNT; source radius = 90% PSF radius approximated as
max(1.0, 1.0 + 0.10 theta^2) arcsec (theta in arcmin, ACIS 1.5 keV); background in a 8-25" annulus,
area-scaled. 0.5-7 keV. Checks the position falls on an active chip (events within 30").
Upper limits: Kraft, Burrows & Nousek (1991) Bayesian 99.73% (3 sigma) limit on source counts.
Flux: 0.5-7 keV unabsorbed, power law Gamma = 1.7, N_H = 6e20 (Galactic); counts->flux factors
approximate (ACIS-S, 1.0e-11 erg/cm2/count in 2008, 1.6e-11 in 2024-26 after the contamination build-up).
L = 4 pi d^2 F with d = 6.64 Mpc. Run chandra_coverage.py first. Run: uv run --no-project -q --with astropy,numpy,scipy python chandra_limits.py
"""
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from scipy import integrate, optimize, stats

HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
D_CM = 6.64 * 3.0857e24
CF = {"9278": 1.0e-11, "29383": 1.6e-11, "29384": 1.6e-11, "31168": 1.6e-11}


def kraft_ul(n, b, cl=0.9973):
    """Upper limit on source counts s for n observed and known background b (Kraft et al. 1991)."""
    post = lambda s: stats.poisson.pmf(n, s + b)
    norm = integrate.quad(post, 0, n + 20 + 10 * np.sqrt(n + b + 1))[0]
    f = lambda smax: integrate.quad(post, 0, smax)[0] / norm - cl
    return optimize.brentq(f, 1e-6, n + 40 + 20 * np.sqrt(n + b + 1))


def main():
    cov = {c["file"]: c for c in json.loads((HERE / "chandra_coverage.json").read_text())}
    res = []
    for fn in sorted((HERE / "chandra").glob("acisf*_evt2.fits.gz")):
        h = fits.open(fn)
        ev, hd = h["EVENTS"].data, h["EVENTS"].header
        names = [hd[f"TTYPE{i}"].lower() for i in range(1, hd["TFIELDS"] + 1)]
        ix, iy = names.index("x") + 1, names.index("y") + 1
        crx, cry = hd[f"TCRVL{ix}"], hd[f"TCRVL{iy}"]
        cpx, cpy = hd[f"TCRPX{ix}"], hd[f"TCRPX{iy}"]
        dx, dy = hd[f"TCDLT{ix}"], hd[f"TCDLT{iy}"]
        # tangent-plane offsets of the target in sky pixels
        cen = SkyCoord(crx, cry, unit="deg")
        lon, lat = cen.spherical_offsets_to(T)
        tx, ty = cpx + lon.deg / dx, cpy + lat.deg / dy
        pix = abs(dx) * 3600
        e = ev["energy"]
        sel = (e > 500) & (e < 7000)
        r = np.hypot(ev["x"] - tx, ev["y"] - ty) * pix
        pnt = SkyCoord(hd["RA_PNT"], hd["DEC_PNT"], unit="deg")
        theta = pnt.separation(T).arcmin
        rs = max(1.0, 1.0 + 0.10 * theta ** 2)
        near = r < 30
        ccds = sorted(set(int(c) for c in ev["ccd_id"][near]))
        n = int((sel & (r < rs)).sum())
        nb = int((sel & (r > 8) & (r < 25)).sum())
        b = nb * rs ** 2 / (25 ** 2 - 8 ** 2)
        exp = float(hd["EXPOSURE"])
        ul = kraft_ul(n, b)
        obsid = str(hd["OBS_ID"]).strip()
        fx = ul / exp * CF[obsid] / 0.9  # 90% EEF correction
        rec = dict(obsid=obsid, date=hd["DATE-OBS"][:10], exposure_ks=round(exp / 1e3, 1),
                   offaxis_arcmin=round(float(theta), 2), src_radius_arcsec=round(rs, 2), ccds_within_30arcsec=ccds,
                   events_within_30arcsec=int(near.sum()), counts=n, background_expected=round(float(b), 3),
                   poisson_p_ge_counts=float(stats.poisson.sf(n - 1, b)) if n > 0 else 1.0,
                   ul_counts_3sigma=round(ul, 2), ul_flux_cgs=float(f"{fx:.2e}"),
                   ul_lum_erg_s=float(f"{fx * 4 * np.pi * D_CM ** 2:.2e}"))
        c = cov[fn.name]
        rec["on_exposed_area"] = any(v["on_exposed_area"] for k, v in c.items() if k.startswith("ccd"))
        if not rec["on_exposed_area"]:
            for k in ("ul_counts_3sigma", "ul_flux_cgs", "ul_lum_erg_s"):
                rec[k] = None
        print(rec)
        res.append(rec)
    (HERE / "chandra_limits.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
