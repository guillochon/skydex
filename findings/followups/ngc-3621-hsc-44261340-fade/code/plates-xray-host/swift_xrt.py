"""Swift XRT (PC mode, 0.3-10 keV) stacked counts at HSC 44261340 for observations inside the 2004.4-2013.0
disappearance window (2011-2012) and after it (2021-2025). Event files: HEASARC Swift archive,
obs/YYYY_MM/<obsid>/xrt/event/sw<obsid>xpcw3po_cl.evt.gz (downloaded to swift/, not committed).
Source circle r = 10" (~50% of the XRT PSF at 1.5 keV). Background: 40-90" annulus around the target, restricted
to the half-plane away from the nucleus (73" away); SN 2024ggi (121") is outside it. The 10" circle also takes
in 5XMM J111813.7-324935 (12.7" away) and unresolved disk emission, so a count excess here is not the star. Exposure from each file's EXPOSURE keyword; vignetting neglected (<10%
within 6'). Upper limit: Kraft et al. (1991) 3 sigma. Flux: 1 XRT PC count/s (0.3-10 keV) ~ 4.5e-11 erg/cm2/s
unabsorbed 0.5-7 keV for Gamma 1.7, N_H 6e20 (approximate, PIMMS-like); /0.5 for the 50% EEF.
Run: uv run --no-project -q --with astropy,numpy,scipy,requests python swift_xrt.py"""
import json
from pathlib import Path
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from chandra_limits import kraft_ul, D_CM
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
NUC = SkyCoord(169.5687958, -32.8138147, unit="deg")
CF = 4.5e-11
x = json.loads((HERE / "xray_search.json").read_text())
sw = [r for r in x["swiftmastr"] if r["dist_arcmin"] < 8 and r["xrt_exposure"] > 0]
(HERE / "swift").mkdir(exist_ok=True)
res = {}
for r in sw:
    obsid = r["obsid"]
    t = Time(r["start_time"], format="mjd")
    fn = HERE / "swift" / f"sw{obsid}xpcw3po_cl.evt.gz"
    if not fn.exists():
        url = f"https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/{t.datetime:%Y_%m}/{obsid}/xrt/event/sw{obsid}xpcw3po_cl.evt.gz"
        q = requests.get(url, timeout=120)
        if q.status_code != 200:
            continue
        fn.write_bytes(q.content)
    h = fits.open(fn)["EVENTS"]
    hd, ev = h.header, h.data
    names = [hd[f"TTYPE{i}"].lower() for i in range(1, hd["TFIELDS"] + 1)]
    ix, iy = names.index("x") + 1, names.index("y") + 1
    cen = SkyCoord(hd[f"TCRVL{ix}"], hd[f"TCRVL{iy}"], unit="deg")
    pix = abs(hd[f"TCDLT{ix}"]) * 3600

    def xy(c):
        lon, lat = cen.spherical_offsets_to(c)
        return hd[f"TCRPX{ix}"] + lon.deg / hd[f"TCDLT{ix}"], hd[f"TCRPX{iy}"] + lat.deg / hd[f"TCDLT{iy}"]
    tx, ty = xy(T); nx, ny = xy(NUC)
    e = ev["pi"] * 10.0  # eV
    sel = (e > 300) & (e < 10000)
    dx, dy = ev["x"][sel] - tx, ev["y"][sel] - ty
    r_ = np.hypot(dx, dy) * pix
    away = (dx * (nx - tx) + dy * (ny - ty)) < 0
    src = int((r_ < 10).sum())
    bkg = int(((r_ > 40) & (r_ < 90) & away).sum())
    area = 0.5 * np.pi * (90 ** 2 - 40 ** 2)
    yr = int(t.decimalyear)
    k = "in_window_2011_2012" if yr <= 2012 else "post_fade_2017_2025"
    d = res.setdefault(k, dict(n_obs=0, exposure_s=0.0, src=0, bkg_counts=0, bkg_area=0.0, obsids=[]))
    d["n_obs"] += 1; d["exposure_s"] += float(hd["EXPOSURE"]); d["src"] += src
    d["bkg_counts"] += bkg; d["bkg_area"] += area; d["obsids"].append(obsid)
for k, d in res.items():
    b = d["bkg_counts"] / (d["bkg_area"] / d["n_obs"]) * np.pi * 10 ** 2  # summed over observations
    ul = kraft_ul(d["src"], b)
    fx = ul / d["exposure_s"] * CF / 0.5
    d.update(p_ge_src=float(__import__('scipy').stats.poisson.sf(d['src'] - 1, b)), bkg_expected=round(float(b), 2), ul_counts_3sigma=round(ul, 2), ul_flux_cgs=float(f"{fx:.2e}"),
             ul_lum_erg_s=float(f"{fx * 4 * np.pi * D_CM ** 2:.2e}"), exposure_ks=round(d["exposure_s"] / 1e3, 1))
    print(k, {kk: v for kk, v in d.items() if kk != "obsids"})
(HERE / "swift_xrt.json").write_text(json.dumps(res, indent=1))
