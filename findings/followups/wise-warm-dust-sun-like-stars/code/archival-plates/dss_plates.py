"""The four stars on every Digitized Sky Survey plate that covers them (POSS-I, POSS-II, UK Schmidt, Quick V).

Adapted from the ASASSN-21js century-plates follow-up (dss_plates.py there), itself adapted from the
POSS-plate check for Gaia DR4 728670102601913728 (poss/poss_plates.py in
github.com/Belzedar94/gaia-dr4-728670102601913728). Calibration uses Gaia DR3 synthetic Johnson-Cousins
photometry for all four stars, so the same method works north and south of dec -30.

1. fetch: 20 arcmin cutouts of every DSS survey from the STScI DSS server (POSS-I O and E, POSS-II/SERC
   blue, red and infrared, Quick V and the two GSC "phase2" scans, which are kept only if they are a
   different plate), and the ESO DSS server's DSS2 scans as a fallback. FITS files go to dss/<star>/
   (not committed: the DSS images are licensed CC BY-NC-SA 4.0). At most 4 requests run at once.
2. calibration catalogue: Gaia DR3 sources within 0.17 deg with G < 19 (for isolation), joined to the
   Gaia DR3 synthetic photometry (Johnson B, V and Cousins R, I).
3. photometry on each plate: an 8 arcsec radius aperture (sky = median in an annulus at 20-30 arcsec)
   at the star and at isolated comparison stars (no Gaia DR3 source within 15 arcsec brighter than
   4 mag fainter than itself), calibrated with a line in instrumental magnitude plus a linear BP-RP
   colour term, fitted to comparison stars within 1.5 mag of the star in the plate's band, clipped at
   3 sigma. Comparison stars within 30 arcsec of the plate edge (scan value 0 or a flat,
   near-saturated strip; see off_plate_mask) are dropped. The error is the scatter of the comparison
   stars' leave-one-out residuals. A 6 arcsec aperture is kept as a check.
   Crowding control: the comparison stars are isolated, but J0623+0053 and J1655-5949 have Gaia
   neighbours within 15 arcsec. Their light in the aperture makes a star look brighter. So the same
   calibration is applied to "crowding twins": stars within 1 mag of the star in G whose crowding
   index (summed G-band flux of Gaia DR3 neighbours within 15 arcsec, relative to the star) is within a
   factor 2 of the star's. Their median dmag is the offset expected from crowding alone.
   Halo control (J0623+0053 only): a G = 8.7 star lies 47" south of it, and its halo and diffraction
   spike cross the star on the deep blue plates. Three blank positions at the same distance from the
   bright star (the mirror point and +/-90 degrees) are measured with the same aperture and annulus.
   Their mean background-subtracted flux is subtracted from the star's flux, and the calibration is
   applied again (dmag_halo_corrected; the spread of the three gives its range). The star's normal magnitude is its Gaia DR3 synthetic magnitude
   (2014-2017). dmag = normal minus plate magnitude; negative means fainter than normal.
4. writes dss_plates.json and dss_plates.csv next to this script.

Run:
    uv run --no-project -q --with astroquery,astropy,photutils,numpy,requests,scipy,psutil python dss_plates.py
"""

import json
import time
from concurrent.futures import ThreadPoolExecutor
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

from targets import TARGETS

try:
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass

HERE = Path(__file__).resolve().parent
SIZE_ARCMIN = 20
URL = "https://archive.stsci.edu/cgi-bin/dss_search"
ESO_URL = "https://archive.eso.org/dss/dss/image"
SURVEYS = ["poss1_blue", "poss1_red", "poss2ukstu_blue", "poss2ukstu_red", "poss2ukstu_ir", "quickv",
           "phase2_gsc1", "phase2_gsc2", "eso_DSS2-blue", "eso_DSS2-red", "eso_DSS2-infrared"]
HALO_STAR = {"J0623+0053": 3123364264204562944}  # Gaia DR3 source_id of the bright neighbour
FALLBACK_BAND = {"poss1_blue": "b", "poss1_red": "r", "poss2ukstu_blue": "b", "poss2ukstu_red": "r",
                 "poss2ukstu_ir": "i", "quickv": "v", "eso_DSS2-blue": "b", "eso_DSS2-red": "r",
                 "eso_DSS2-infrared": "i"}


def band_of(emulsion, name):
    """Plate band from the emulsion: 103aO and IIIaJ -> B, IIaD -> V, 103aE and IIIaF -> R, IVN -> I."""
    e = emulsion.upper()
    for key, b in (("103AO", "b"), ("IIIAJ", "b"), ("IIAD", "v"), ("103AE", "r"), ("IIIAF", "r"), ("IVN", "i")):
        if key in e:
            return b
    return FALLBACK_BAND.get(name)


def get(star, name, cache):
    p = TARGETS[star]
    out = cache / f"{name}.fits"
    if out.exists() or (cache / f"{name}.none").exists():
        return
    if name.startswith("eso_"):
        url, params = ESO_URL, {"ra": f"{p['ra']}", "dec": f"{p['dec']}", "equinox": "J2000", "x": SIZE_ARCMIN,
                                "y": SIZE_ARCMIN, "Sky-Survey": name[4:], "mime-type": "download-fits"}
    else:
        url, params = URL, dict(v=name, r=f"{p['ra']}", d=f"{p['dec']}", e="J2000", h=SIZE_ARCMIN,
                                w=SIZE_ARCMIN, f="fits")
    r = None
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=300, params=params)
            r.raise_for_status()
            break
        except requests.RequestException as err:
            print(f"{star} {name}: {err}, retry {attempt + 1}")
            r = None
            time.sleep(5)
    if r is None or r.content[:6] != b"SIMPLE":
        print(f"{star} {name}: no FITS returned")
        (cache / f"{name}.none").write_text("no FITS returned\n")
        return
    out.write_bytes(r.content)


def header_info(path):
    h = fits.open(path)[0].header
    d = str(h["DATE-OBS"]).strip()
    if "/" in d:  # ESO headers: 1991/04/20 or dd/mm/yy
        a = d.split("/")
        d = f"{a[0]}-{a[1]}-{a[2]}" if len(a[0]) == 4 else f"19{a[2]}-{a[1]}-{a[0]}"
    return (d, str(h.get("PLATEID", "")).strip(), str(h.get("SURVEY", "")).strip(),
            str(h.get("EMULSION", "")).strip(), str(h.get("FILTER", "")).strip(),
            float(h.get("EXPOSURE", np.nan)))


def plates(cache):
    """The distinct plates: one per PLATEID, in date order (STScI products first)."""
    info, seen, out = {}, set(), {}
    for name in SURVEYS:
        if (cache / f"{name}.fits").exists():
            info[name] = header_info(cache / f"{name}.fits")
    for name in SURVEYS:
        if name not in info:
            continue
        d, pid, survey, emul, *_ = info[name]
        key = pid  # the ESO scans of a plate carry a date one day off from the STScI header
        if key in seen:
            continue
        seen.add(key)
        out[name] = (survey or name, band_of(emul, name))
    return dict(sorted(out.items(), key=lambda kv: info[kv[0]][0])), info


def gaia_field(star, cache):
    p = TARGETS[star]
    fn = cache / "gaia_field.ecsv"
    if not fn.exists():
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
        t = Gaia.launch_job_async(f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag AS g,
            g.bp_rp, s.b_jkc_mag, s.v_jkc_mag, s.r_jkc_mag, s.i_jkc_mag
            FROM gaiadr3.gaia_source AS g LEFT JOIN gaiadr3.synthetic_photometry_gspc AS s
            ON s.source_id = g.source_id
            WHERE 1=CONTAINS(POINT(g.ra, g.dec), CIRCLE({p['ra']}, {p['dec']}, 0.17))
            AND g.phot_g_mean_mag < 19""").get_results()
        t.write(fn, overwrite=True)
    t = Table.read(fn)

    def arr(c):
        return np.asarray(c.filled(np.nan) if hasattr(c, "filled") else c, float)

    mags = {b: arr(t[f"{b}_jkc_mag"]) for b in "bvri"}
    return t, SkyCoord(t["ra"], t["dec"], unit="deg"), arr(t["g"]), arr(t["bp_rp"]), mags


def background(img, annulus):
    out = []
    for mk in annulus.to_mask():
        v = mk.multiply(img)
        out.append(np.nan if v is None else np.median(v[mk.data > 0]))
    return np.array(out)


def off_plate_mask(img):
    """Pixels beyond the plate edge: the scan there is 0 or a flat, near-saturated strip. Flags pixels
    whose local (8x8-binned, 9-bin median) background is <= 0 or more than 3x the image median."""
    from scipy.ndimage import median_filter, zoom
    sm = img[: img.shape[0] // 8 * 8, : img.shape[1] // 8 * 8]
    sm = sm.reshape(sm.shape[0] // 8, 8, sm.shape[1] // 8, 8).mean(axis=(1, 3))
    bg = median_filter(sm, size=9, mode="nearest")
    ref = np.median(bg)
    bad = (bg <= 0) | (bg > 3 * ref) | (sm <= 0)
    up = zoom(bad.astype(np.uint8), 8, order=0).astype(bool)
    up = np.pad(up, ((0, img.shape[0] - up.shape[0]), (0, img.shape[1] - up.shape[1])), mode="edge")
    return up | (img <= 0)


def on_plate(bad, annulus):
    """True where neither the aperture area nor the sky annulus touches off-plate pixels."""
    out = []
    for mk in annulus.to_mask():
        v = mk.multiply(bad.astype(float))  # the aperture lies inside the cutout (see `inside`)
        out.append(v is not None and not bool(np.any(v > 0)))
    return np.array(out)


def phot_plate(img, w, c, mags, bprp, it, band, iso, rarc, ann, extra=None):
    x, y = w.world_to_pixel(c)
    pix = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
    edge = ann[1] / pix + 2
    inside = (x > edge) & (y > edge) & (x < img.shape[1] - edge) & (y < img.shape[0] - edge)
    pos = np.c_[x, y]
    ap, an = CircularAperture(pos, rarc / pix), CircularAnnulus(pos, ann[0] / pix, ann[1] / pix)
    flux = np.asarray(aperture_photometry(img, ap)["aperture_sum"]) - background(img, an) * ap.area
    m = -2.5 * np.log10(np.clip(flux, 1e-3, None))
    mag = mags[band]
    norm = mag[it]
    onp = np.zeros(len(x), bool)
    onp[inside] = on_plate(off_plate_mask(img), CircularAperture(pos[inside], ann[1] / pix))
    if not onp[it]:
        raise ValueError("the star's sky annulus runs off the scanned plate")
    good = inside & onp & iso & np.isfinite(mag) & np.isfinite(bprp) & (flux > 0)
    good[it] = False

    def design(mm, cc):
        return np.c_[np.ones(np.size(mm)), mm, cc]

    sel = good & (np.abs(mag - norm) < 1.5)
    for _ in range(6):
        coef, *_ = np.linalg.lstsq(design(m[sel], bprp[sel]), mag[sel], rcond=None)
        res = mag - design(m, bprp) @ coef
        sel &= np.abs(res) < 3 * max(1.4826 * np.median(np.abs(res[sel])), 0.03)
    dmag = float(norm - (design(np.array([m[it]]), np.array([bprp[it]])) @ coef)[0])
    loo = []
    for k in np.where(sel)[0]:
        s2 = sel.copy()
        s2[k] = False
        cf, *_ = np.linalg.lstsq(design(m[s2], bprp[s2]), mag[s2], rcond=None)
        loo.append(mag[k] - (design(np.array([m[k]]), np.array([bprp[k]])) @ cf)[0])
    loo = np.array(loo)
    halo = {}
    if extra is not None:
        ex = np.array([w.world_to_pixel(e) for e in extra])
        fe = np.asarray(aperture_photometry(img, CircularAperture(ex, rarc / pix))["aperture_sum"]) -             background(img, CircularAnnulus(ex, ann[0] / pix, ann[1] / pix)) * ap.area
        frac = fe / flux[it]
        corr = [float(norm - (design(np.array([-2.5 * np.log10(flux[it] - f)]), np.array([bprp[it]])) @ coef)[0])
                for f in (fe.mean(), fe.min(), fe.max())]
        halo = dict(halo_flux_fraction=[round(float(v), 3) for v in frac], dmag_halo_corrected=round(corr[0], 3),
                    dmag_halo_corrected_range=[round(min(corr[1:]), 3), round(max(corr[1:]), 3)])
    return dict(**halo, dmag=round(dmag, 3), dmag_err=round(float(np.std(loo)), 3), n_comp=int(sel.sum()),
                n_comp_fainter=int((loo < dmag).sum()), slope=round(float(coef[1]), 2),
                colour_term=round(float(coef[2]), 3), normal_mag=round(float(norm), 3),
                plate_mag=round(float(norm - dmag), 3), pix=pix,
                dm_all=mag - design(m, bprp) @ coef, usable=inside & onp & np.isfinite(mag) & (flux > 0))


def do_star(star):
    cache = HERE / "dss" / star
    use, info = plates(cache)
    t, c, g, bprp, mags = gaia_field(star, cache)
    sid = np.asarray(t["source_id"])
    it = int(np.where(sid == TARGETS[star]["source_id"])[0][0])
    sep = c.separation(c[it]).arcsec
    neigh = [dict(source_id=int(sid[k]), sep_arcsec=round(float(sep[k]), 1), g=round(float(g[k]), 2))
             for k in np.argsort(sep) if 0 < sep[k] < 30]
    print(f"{star}: G {g[it]:.2f} BP-RP {bprp[it]:.2f}; synthetic B {mags['b'][it]:.3f} V {mags['v'][it]:.3f} "
          f"R {mags['r'][it]:.3f} I {mags['i'][it]:.3f}; Gaia DR3 neighbours within 30 arcsec: {neigh}")
    iso = np.ones(len(t), bool)
    a1, a2, _, _ = c.search_around_sky(c, 15 * u.arcsec)
    for a, b in zip(a1, a2):
        if a != b and g[b] < g[a] + 4:
            iso[a] = False
    crowd = np.zeros(len(t))
    for a, b in zip(*c.search_around_sky(c, 15 * u.arcsec)[:2]):
        if a != b:
            crowd[a] += 10 ** (-0.4 * (g[b] - g[a]))
    ci = crowd[it]
    twins = (np.abs(g - g[it]) < 1) & (np.arange(len(t)) != it) & np.isfinite(bprp) &         ((crowd >= ci / 2) & (crowd <= ci * 2) if ci > 0.01 else (crowd <= 0.01))
    print(f"{star}: crowding index {ci:.3f}; {twins.sum()} crowding twins")
    extra = None
    if star in HALO_STAR:
        B = c[int(np.where(sid == HALO_STAR[star])[0][0])]
        d0, pa0 = B.separation(c[it]), B.position_angle(c[it])
        extra = [B.directional_offset_by(pa0 + a * u.deg, d0) for a in (180, 90, -90)]
        print(f"{star}: halo controls at {d0.arcsec:.1f} arcsec from the G = {g[np.where(sid == HALO_STAR[star])[0][0]]:.2f} star")
    out = dict(target=dict(source_id=int(sid[it]), crowding_index_15arcsec=round(float(ci), 4), g=round(float(g[it]), 3), bp_rp=round(float(bprp[it]), 3),
                           synthetic={b: round(float(mags[b][it]), 3) for b in "bvri"},
                           neighbours_within_30arcsec=neigh,
                           flux_fraction_neighbours_within_8arcsec_G=round(float(sum(
                               10 ** (-0.4 * (n["g"] - g[it])) for n in neigh if n["sep_arcsec"] < 8)), 4)),
               headers={k: dict(zip(("date_obs", "plate", "survey", "emulsion", "filter", "exposure_min"), v))
                        for k, v in info.items()},
               plates={})
    rows = []
    for name, (series, band) in use.items():
        h = fits.open(cache / f"{name}.fits")[0]
        img, w = h.data.astype(float), WCS(h.header)
        d, pid, survey, emul, filt, exp = info[name]
        x, y = w.world_to_pixel(c[it])
        yi, xi = int(round(float(y))), int(round(float(x)))
        peak = float(img[yi - 2:yi + 3, xi - 2:xi + 3].max())
        a8 = phot_plate(img, w, c, mags, bprp, it, band, iso, 8.0, (20, 30), extra)
        a6 = phot_plate(img, w, c, mags, bprp, it, band, iso, 6.0, (20, 30))
        ok = twins & a8.pop("usable")
        a6.pop("usable")
        tw = a8.pop("dm_all")[ok]
        a6.pop("dm_all")
        a8["crowding_twins"] = dict(n=int(ok.sum()), median_dmag=round(float(np.median(tw)), 3) if ok.any() else None,
                                    robust_sigma=round(float(1.4826 * np.median(np.abs(tw - np.median(tw)))), 3)
                                    if ok.any() else None)
        tm = Time(d[:10])
        rec = dict(star=star, dss_product=name, series=series, plate=pid, date_obs=d,
                   decimalyear=round(float(tm.decimalyear), 3), mjd=float(tm.mjd), band=band.upper(),
                   emulsion=emul, filter=filt, pixel_arcsec=round(a8.pop("pix"), 3),
                   peak_over_plate_max=round(peak / float(img.max()), 3), **a8,
                   check_6arcsec=dict(dmag=a6["dmag"], dmag_err=a6["dmag_err"], n_comp=a6["n_comp"]))
        out["plates"][name] = rec
        rows.append(rec)
        print(f"{star} {series:9s} {d} plate {pid}: {band.upper()} = {rec['plate_mag']:.2f}, dmag "
              f"{a8['dmag']:+.3f} +/- {a8['dmag_err']:.3f} (6\": {a6['dmag']:+.3f}); {a8['n_comp']} comps, "
              f"{a8['n_comp_fainter']} fainter; peak/max {rec['peak_over_plate_max']:.2f}; "
              f"twins {a8['crowding_twins']}; halo {a8.get('halo_flux_fraction')} -> "
              f"{a8.get('dmag_halo_corrected')} {a8.get('dmag_halo_corrected_range')}")
    return out, rows


def main():
    jobs = [(s, n) for s in TARGETS for n in SURVEYS]
    for s in TARGETS:
        (HERE / "dss" / s).mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda sn: get(sn[0], sn[1], HERE / "dss" / sn[0]), jobs))
    allout, allrows = {}, []
    for s in TARGETS:
        allout[s], rows = do_star(s)
        allrows += rows
    (HERE / "dss_plates.json").write_text(json.dumps(allout, indent=1))
    with open(HERE / "dss_plates.csv", "w") as f:
        f.write("star,series,plate,date_obs,decimalyear,band,normal_mag,plate_mag,dmag,dmag_err,n_comp,"
                "n_comp_fainter,dmag_6arcsec,dmag_err_6arcsec,peak_over_plate_max,n_crowding_twins,"
                "crowding_twins_median_dmag,crowding_twins_sigma,dmag_halo_corrected\n")
        for r in allrows:
            tw = r["crowding_twins"]
            f.write(f"{r['star']},{r['series']},{r['plate']},{r['date_obs']},{r['decimalyear']},{r['band']},"
                    f"{r['normal_mag']},{r['plate_mag']},{r['dmag']},{r['dmag_err']},{r['n_comp']},"
                    f"{r['n_comp_fainter']},{r['check_6arcsec']['dmag']},{r['check_6arcsec']['dmag_err']},"
                    f"{r['peak_over_plate_max']},{tw['n']},{tw['median_dmag']},{tw['robust_sigma']},"
                    f"{r.get('dmag_halo_corrected', '')}\n")


if __name__ == "__main__":
    main()
