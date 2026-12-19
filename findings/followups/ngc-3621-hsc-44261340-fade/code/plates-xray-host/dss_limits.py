"""Point-source limits for an outburst of HSC 44261340 (NGC 3621) on the Digitized Sky Survey plates.

The star (pre-fade I ~ 22.7) is far below every plate limit; the question is only whether any plate
shows a point source at its position that a giant eruption (SN impostor, LRN) would have produced.

1. fetch 15' cutouts of every DSS survey from STScI and ESO; keep one image per distinct plate.
2. Gaia DR3 stars (G < 20.5) within 0.13 deg; B, R, I for each from G and BP-RP through a quadratic
   colour relation fitted to the stars with Gaia synthetic photometry (extrapolated to faint stars).
3. per plate: 3" radius aperture, sky from a 6-9" annulus (local, so the smooth galaxy light cancels).
   Zero point: instrumental mag vs catalogue mag for isolated stars, fitted as a quadratic over the
   faint end (catalogue mag > plate-limit - 3). Noise: net fluxes in 400 random apertures on the
   galaxy disk (45-110" from the nucleus; the target is at 73", > 6" from any Gaia source), which includes the HII-region
   and disk structure. Limit = flux at target + 3 sigma (if positive) or 3 sigma, converted to mag.
4. absolute mag: mu = 29.11, Galactic E(B-V) = 0.071 (A_B 0.29, A_V 0.22, A_R 0.18, A_I 0.13).
Writes dss_limits.json / .csv next to the script. FITS cache: ./dss (not committed, CC BY-NC-SA).

Run: uv run --no-project -q --with astroquery,astropy,photutils,numpy,requests python dss_limits.py
"""
import json
import time
from pathlib import Path

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry

try:
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass

HERE = Path(__file__).resolve().parent
CACHE = HERE / "dss"
RA, DEC = 169.553735, -32.828286
NUC = SkyCoord(169.568792, -32.812558, unit="deg")  # NGC 3621 nucleus (NED)
MU = 29.11
A = {"b": 0.29, "v": 0.22, "r": 0.18, "i": 0.13}
SIZE = 15
STSCI = "https://archive.stsci.edu/cgi-bin/dss_search"
ESO = "https://archive.eso.org/dss/dss/image"
SURVEYS = ["poss1_blue", "poss1_red", "poss2ukstu_blue", "poss2ukstu_red", "poss2ukstu_ir", "quickv",
           "phase2_gsc1", "phase2_gsc2", "eso_DSS1", "eso_DSS2-blue", "eso_DSS2-red", "eso_DSS2-infrared"]
RAP, ANN = 3.0, (6.0, 9.0)


def fetch():
    CACHE.mkdir(exist_ok=True)
    for name in SURVEYS:
        out = CACHE / f"{name}.fits"
        if out.exists():
            continue
        if name.startswith("eso_"):
            url, p = ESO, {"ra": RA, "dec": DEC, "equinox": "J2000", "x": SIZE, "y": SIZE,
                           "Sky-Survey": name[4:], "mime-type": "download-fits"}
        else:
            url, p = STSCI, dict(v=name, r=RA, d=DEC, e="J2000", h=SIZE, w=SIZE, f="fits")
        r = None
        for k in range(4):
            try:
                r = requests.get(url, params=p, timeout=300)
                r.raise_for_status()
                break
            except requests.RequestException as e:
                print(name, e)
                time.sleep(5)
        if r is not None and r.content[:6] == b"SIMPLE":
            out.write_bytes(r.content)
        else:
            print(name, "no FITS")


def hdr(name):
    h = fits.open(CACHE / f"{name}.fits")[0].header
    d = str(h.get("DATE-OBS", "")).strip()
    if "/" in d:
        a = d.split("/")
        d = f"{a[0]}-{a[1]}-{a[2]}" if len(a[0]) == 4 else f"19{a[2]}-{a[1]}-{a[0]}"
    return dict(date=d[:10], plate=str(h.get("PLATEID", "")).strip(), survey=str(h.get("SURVEY", "")).strip(),
                emulsion=str(h.get("EMULSION", "")).strip(), filter=str(h.get("FILTER", "")).strip(),
                exposure_min=float(h.get("EXPOSURE", np.nan)))


def band_of(info):
    s, e, f = info["survey"].upper(), info["emulsion"].upper(), info["filter"].upper()
    if "IR" in s or "-I" in s or "IV-N" in e:
        return "i"
    if s.endswith("J") or "BLUE" in s or "103A-O" in e or "IIIA-J" in e or s.endswith("-O") or "GG395" in f:
        return "b"
    if "QV" in s or "V" == s[-1:] or "IIA-D" in e:
        return "v"
    return "r"


def gaia():
    fn = CACHE / "gaia.ecsv"
    if not fn.exists():
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
        Gaia.launch_job_async(f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag AS g,g.bp_rp,
            s.b_jkc_mag,s.v_jkc_mag,s.r_jkc_mag,s.i_jkc_mag FROM gaiadr3.gaia_source g
            LEFT JOIN gaiadr3.synthetic_photometry_gspc s ON s.source_id=g.source_id
            WHERE 1=CONTAINS(POINT(g.ra,g.dec),CIRCLE({RA},{DEC},0.13)) AND g.phot_g_mean_mag<20.5""").get_results().write(fn)
    t = Table.read(fn)
    f = lambda c: np.asarray(t[c].filled(np.nan) if hasattr(t[c], "filled") else t[c], float)
    g, bprp = f("g"), f("bp_rp")
    mags = {}
    for b in "bvri":
        m = f(f"{b}_jkc_mag")
        s = np.isfinite(m) & np.isfinite(bprp) & (bprp > 0.3) & (bprp < 3)
        cf = np.polyfit(bprp[s], m[s] - g[s], 2)
        mags[b] = np.where(np.isfinite(bprp), g + np.polyval(cf, np.clip(bprp, 0.3, 3)), np.nan)
    return t, SkyCoord(t["ra"], t["dec"], unit="deg"), g, mags


def netflux(img, pos, pix):
    ap = CircularAperture(pos, RAP / pix)
    an = CircularAnnulus(pos, ANN[0] / pix, ANN[1] / pix)
    s = np.asarray(aperture_photometry(img, ap)["aperture_sum"], float)
    bg = np.array([np.median(m.multiply(img)[m.data > 0]) if m.multiply(img) is not None else np.nan
                   for m in an.to_mask()])
    return s - bg * ap.area


def main():
    fetch()
    t, c, g, mags = gaia()
    T = SkyCoord(RA, DEC, unit="deg")
    infos = {n: hdr(n) for n in SURVEYS if (CACHE / f"{n}.fits").exists()}
    seen, rows = set(), []
    rng = np.random.default_rng(1)
    for name, info in sorted(infos.items(), key=lambda kv: kv[1]["date"]):
        key = (info["plate"], info["date"])
        if key in seen:
            continue
        seen.add(key)
        h = fits.open(CACHE / f"{name}.fits")[0]
        img, w = h.data.astype(float), WCS(h.header)
        pix = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
        band = band_of(info)
        x, y = w.world_to_pixel(c)
        edge = ANN[1] / pix + 3
        inside = (x > edge) & (y > edge) & (x < img.shape[1] - edge) & (y < img.shape[0] - edge)
        sep_nuc = c.separation(NUC).arcsec
        _, d2, _ = c.match_to_catalog_sky(c, nthneighbor=2)
        iso = (d2.arcsec > 12) & (sep_nuc > 300) & inside & np.isfinite(mags[band])
        fl = netflux(img, np.c_[x[iso], y[iso]], pix)
        ok = fl > 0
        m_ins = -2.5 * np.log10(fl[ok])
        m_cat = mags[band][iso][ok]
        # faint-end zero point: stars fainter than 16, quadratic, 3-sigma clipped
        s = m_cat > 16
        for _ in range(6):
            cf = np.polyfit(m_ins[s], m_cat[s], 2)
            res = m_cat - np.polyval(cf, m_ins)
            sig = 1.4826 * np.median(np.abs(res[s]))
            s &= np.abs(res) < 3 * sig
        # random apertures on the disk
        rx, ry = [], []
        while len(rx) < 400:
            th, rr = rng.uniform(0, 2 * np.pi), rng.uniform(45, 110)
            p = NUC.directional_offset_by(th * u.rad, rr * u.arcsec)
            if p.separation(T).arcsec < 10 or c.separation(p).arcsec.min() < 6:
                continue
            px, py = w.world_to_pixel(p)
            rx.append(float(px)); ry.append(float(py))
        fr = netflux(img, np.c_[rx, ry], pix)
        fr = fr[np.isfinite(fr)]
        sd = 1.4826 * np.median(np.abs(fr - np.median(fr)))
        # empty-sky reference: random apertures 400-420" from the nucleus, away from stars
        sx, sy = [], []
        while len(sx) < 400:
            p = NUC.directional_offset_by(rng.uniform(0, 2 * np.pi) * u.rad, rng.uniform(380, 420) * u.arcsec)
            if c.separation(p).arcsec.min() < 10:
                continue
            px, py = w.world_to_pixel(p)
            if edge < px < img.shape[1] - edge and edge < py < img.shape[0] - edge:
                sx.append(float(px)); sy.append(float(py))
        fs = netflux(img, np.c_[sx, sy], pix)
        fs = fs[np.isfinite(fs)]
        sd_sky = 1.4826 * np.median(np.abs(fs - np.median(fs)))
        sky_lim = float(np.polyval(cf, -2.5 * np.log10(3 * sd_sky)))
        tx, ty = w.world_to_pixel(T)
        ft = float(netflux(img, np.c_[[float(tx)], [float(ty)]], pix)[0]) - float(np.median(fr))
        lim_flux = max(ft, 0) + 3 * sd
        lim_mag = float(np.polyval(cf, -2.5 * np.log10(lim_flux)))
        # faintest calibrator actually used, to flag extrapolation
        faint_cal = float(np.max(m_cat[s]))
        yr = Time(info["date"]).decimalyear if info["date"] else np.nan
        rec = dict(dss=name, **info, decimalyear=round(float(yr), 3), band=band.upper(), pixel_arcsec=round(pix, 2),
                   n_cal=int(s.sum()), cal_scatter=round(float(sig), 3), faintest_cal=round(faint_cal, 2),
                   target_excess_sigma=round(ft / sd, 2), limit_mag_3sigma=round(lim_mag, 2),
                   limit_absmag=round(lim_mag - MU - A[band], 2), empty_sky_limit_mag=round(sky_lim, 2),
                   disk_noise_over_sky=round(float(sd / sd_sky), 2),
                   frac_random_above_target=round(float(np.mean(fr - np.median(fr) > ft)), 3))
        rows.append(rec)
        print(f"{rec['date']} {info['survey']:8s} {info['plate']:6s} {band.upper()} excess {ft / sd:+.2f} sig "
              f"limit {lim_mag:.2f} (M {rec['limit_absmag']:.2f}) sky-lim {sky_lim:.2f} disk/sky {sd/sd_sky:.1f} cal {s.sum()} sc {sig:.2f}")
    (HERE / "dss_limits.json").write_text(json.dumps(rows, indent=1))
    keys = list(rows[0])
    with open(HERE / "dss_limits.csv", "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
