"""Gaia DR4 4404112795931977984 (IRAS F15452-0120) on the Digitized Sky Survey plates (POSS-I 1950s,
UK Schmidt / POSS-II 1975-2000).

Adapted from the POSS-plate check for Gaia DR4 728670102601913728 (poss/poss_plates.py in
github.com/Belzedar94/gaia-dr4-728670102601913728), with Gaia DR3 synthetic Johnson-Cousins
photometry in place of Pan-STARRS1 (the same calibration as the ASASSN-21js plate follow-up).

1. fetch: 20 arcmin cutouts of every DSS survey that covers the star from the STScI DSS server
   (POSS-I O and E = poss1_blue/red; poss2ukstu_blue/red/ir; Quick V and the
   two GSC "phase2" scans, which are kept only if they are a different plate). FITS files go to the
   cache folder (default ./dss, not committed: the DSS images are licensed CC BY-NC-SA 4.0).
2. calibration catalogue: Gaia DR3 sources within 0.17 deg with G < 19 (for isolation), joined to
   the Gaia DR3 synthetic photometry (Johnson B, V and Cousins R, I) for the stars that have it.
3. photometry on each plate: an 8 arcsec radius aperture that holds the whole profile of a bright,
   near-saturated star (sky = median in an annulus at 20-30 arcsec), at the star and at isolated
   comparison stars (no Gaia DR3 source within 15 arcsec brighter than 4 mag fainter than itself),
   with every Gaia position moved to the plate epoch with its proper motion (the target moves 2.6 arcsec
   between 1950 and 2016),
   calibrated with a line in instrumental magnitude plus a linear BP-RP colour term, fitted to
   comparison stars within 1.5 mag of the star in the plate's band, clipped at 3 sigma. The error is
   the scatter of the comparison stars' leave-one-out residuals. A 6 arcsec aperture is kept as a check.
   The star's normal magnitude is its Gaia DR3 synthetic magnitude (Gaia DR3 data 2014-2017, before the
   plates). Gaia DR3 published no XP spectra, and so no synthetic photometry, for this star. Its
   normal B, V, R and I are therefore predicted from its Gaia G and BP-RP with a colour transformation
   (band - G = quadratic in BP-RP) fitted to the field stars that have synthetic photometry and
   0.8 < BP-RP < 2.8; the fit's robust scatter is reported as a systematic error that shifts all
   plates of a band together. dmag = normal minus plate magnitude; negative means fainter than normal. POSS-I O
   (103a-O) is calibrated against synthetic B and POSS-I E (103a-E + red plexiglass) against R.
4. writes dss_plates.json and dss_plates.csv next to this script.

Run:
    uv run --no-project -q --with astroquery,astropy,photutils,numpy,requests,scipy python dss_plates.py [--cache DIR]
"""

import argparse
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

HERE = Path(__file__).resolve().parent
SOURCE_ID = 4404112795931977984
RA, DEC = 236.9690791, -1.4991597
SIZE_ARCMIN = 20
URL = "https://archive.stsci.edu/cgi-bin/dss_search"
# DSS survey -> (series label, Gaia synthetic band)
SURVEYS = {
    "poss1_blue": ("POSS-I O", "b"),
    "poss1_red": ("POSS-I E", "r"),
    "poss2ukstu_blue": ("SERC-J", "b"),
    "poss2ukstu_red": ("SERC-ER", "r"),
    "poss2ukstu_ir": ("SERC-I", "i"),
    "quickv": ("Quick V", "v"),
    "phase2_gsc1": (None, None),
    "phase2_gsc2": (None, None),
    # the ESO DSS server holds some DSS2 scans that STScI does not serve for this field
    "eso_DSS2-blue": ("SERC-J", "b"),
    "eso_DSS2-red": ("SERC-ER", "r"),
    "eso_DSS2-infrared": ("SERC-I", "i"),
}
ESO_URL = "https://archive.eso.org/dss/dss/image"


def fetch(cache):
    cache.mkdir(exist_ok=True, parents=True)
    for name in SURVEYS:
        out = cache / f"{name}.fits"
        if out.exists():
            continue
        if name.startswith("eso_"):
            url, params = ESO_URL, {"ra": f"{RA}", "dec": f"{DEC}", "equinox": "J2000", "x": SIZE_ARCMIN,
                                    "y": SIZE_ARCMIN, "Sky-Survey": name[4:], "mime-type": "download-fits"}
        else:
            url, params = URL, dict(v=name, r=f"{RA}", d=f"{DEC}", e="J2000", h=SIZE_ARCMIN, w=SIZE_ARCMIN, f="fits")
        for attempt in range(4):
            try:
                r = requests.get(url, timeout=300, params=params)
                r.raise_for_status()
                break
            except requests.RequestException as err:
                print(f"{name}: {err}, retry {attempt + 1}")
                time.sleep(5)
        if r.content[:6] != b"SIMPLE":
            print(f"{name}: no FITS returned")
            continue
        out.write_bytes(r.content)


def header_info(cache, name):
    h = fits.open(cache / f"{name}.fits")[0].header
    d = str(h["DATE-OBS"]).strip()
    if "/" in d:  # ESO headers: 1991/04/20 or dd/mm/yy
        a = d.split("/")
        d = f"{a[0]}-{a[1]}-{a[2]}" if len(a[0]) == 4 else f"19{a[2]}-{a[1]}-{a[0]}"
    return (d, str(h.get("PLATEID", "")).strip(), str(h.get("SURVEY", "")).strip(),
            str(h.get("EMULSION", "")).strip(), str(h.get("FILTER", "")).strip(),
            float(h.get("EXPOSURE", np.nan)))


def plates(cache):
    """The distinct plates: one per (PLATEID, date), in date order."""
    seen, out = set(), {}
    info = {}
    for name in SURVEYS:
        if (cache / f"{name}.fits").exists():
            info[name] = header_info(cache, name)
            d, pid, survey, emul, filt, exp = info[name]
            print(f"{name:16s} {d} plate {pid:6s} survey {survey} emulsion {emul} filter {filt} exp {exp}")
    for name, (series, band) in SURVEYS.items():
        if name not in info:
            continue
        d, pid, survey, *_ = info[name]
        key = (pid, d[:10])
        if key in seen:
            continue
        if series is None:  # a GSC scan of a plate not seen above: label it from its header
            series, band = {"J": ("SERC-J", "b"), "R": ("SERC-ER", "r"), "V": ("Quick V", "v")}.get(
                survey[-1:] if survey else "", (survey, "r"))
        seen.add(key)
        if survey:  # the plate header names the series (SERC-I, SERC-QV, AAO-GR)
            series = {"SERC-QV": "SERC-QV", "AAO-GR": "AAO-R"}.get(survey, survey)
        out[name] = (series, band)
    return dict(sorted(out.items(), key=lambda kv: info[kv[0]][0])), info


def gaia_field(cache):
    fn = cache / "gaia_field_pm.ecsv"
    if not fn.exists():
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
        t = Gaia.launch_job_async(f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag AS g,
            g.bp_rp, g.pmra, g.pmdec, s.b_jkc_mag, s.v_jkc_mag, s.r_jkc_mag, s.i_jkc_mag
            FROM gaiadr3.gaia_source AS g LEFT JOIN gaiadr3.synthetic_photometry_gspc AS s
            ON s.source_id = g.source_id
            WHERE 1=CONTAINS(POINT(g.ra, g.dec), CIRCLE({RA}, {DEC}, 0.17)) AND g.phot_g_mean_mag < 19""").get_results()
        t.write(fn, overwrite=True)
    t = Table.read(fn)
    mags = {b: np.asarray(t[f"{b}_jkc_mag"].filled(np.nan) if hasattr(t[f"{b}_jkc_mag"], "filled")
                          else t[f"{b}_jkc_mag"], float) for b in "bvri"}
    g = np.asarray(t["g"], float)
    bprp = np.asarray(t["bp_rp"].filled(np.nan) if hasattr(t["bp_rp"], "filled") else t["bp_rp"], float)
    for k in ("pmra", "pmdec"):
        t[k] = np.nan_to_num(np.asarray(t[k].filled(0) if hasattr(t[k], "filled") else t[k], float))
    return t, SkyCoord(t["ra"], t["dec"], unit="deg"), g, bprp, mags


def at_epoch(t, year):
    """Gaia DR3 positions (epoch 2016.0) moved to a decimal year with the proper motions."""
    dt = year - 2016.0
    dec = np.asarray(t["dec"], float) + np.asarray(t["pmdec"]) * dt / 3.6e6
    ra = np.asarray(t["ra"], float) + np.asarray(t["pmra"]) * dt / 3.6e6 / np.cos(np.radians(dec))
    return SkyCoord(ra, dec, unit="deg")


def centroid_offset(img, w, c0, pix, box_arcsec=10.0):
    """Offset (arcsec) of the background-subtracted flux-weighted centroid from the predicted position."""
    x, y = w.world_to_pixel(c0)
    r = int(np.ceil(box_arcsec / pix))
    xi, yi = int(round(float(x))), int(round(float(y)))
    sub = img[yi - r:yi + r + 1, xi - r:xi + r + 1].astype(float)
    sub = np.clip(sub - np.median(img[yi - 3 * r:yi + 3 * r, xi - 3 * r:xi + 3 * r]), 0, None)
    yy, xx = np.mgrid[yi - r:yi + r + 1, xi - r:xi + r + 1]
    cx, cy = (sub * xx).sum() / sub.sum(), (sub * yy).sum() / sub.sum()
    return round(float(np.hypot(cx - x, cy - y) * pix), 2)


def transform_normal(g, bprp, mags, it):
    """Predict the target's synthetic B/V/R/I from G and BP-RP (field-star quadratic fit)."""
    out = {}
    for b in "bvri":
        m = mags[b]
        s = np.isfinite(m) & np.isfinite(bprp) & (bprp > 0.8) & (bprp < 2.8)
        s[it] = False
        for _ in range(5):
            cf = np.polyfit(bprp[s], m[s] - g[s], 2)
            res = m - g - np.polyval(cf, bprp)
            sig = 1.4826 * np.median(np.abs(res[s]))
            s &= np.abs(res) < 3 * max(sig, 0.01)
        pred = float(g[it] + np.polyval(cf, bprp[it]))
        if not np.isfinite(m[it]):
            m[it] = pred
        out[b] = dict(predicted=round(pred, 3), n_stars=int(s.sum()), robust_scatter=round(float(sig), 3),
                      coeffs=[round(float(c), 4) for c in cf])
    return out


def background(img, annulus):
    out = []
    for mk in annulus.to_mask():
        v = mk.multiply(img)
        out.append(np.nan if v is None else np.median(v[mk.data > 0]))
    return np.array(out)


def phot_plate(img, w, c, mags, bprp, it, band, iso, rarc, ann):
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
    good = inside & iso & np.isfinite(mag) & np.isfinite(bprp) & (flux > 0)
    good[it] = False
    design = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, cc]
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
    return dict(dmag=round(dmag, 3), dmag_err=round(float(np.std(loo)), 3), n_comp=int(sel.sum()),
                n_comp_fainter=int((loo < dmag).sum()), slope=round(float(coef[1]), 2),
                colour_term=round(float(coef[2]), 3), normal_mag=round(float(norm), 3),
                plate_mag=round(float(norm - dmag), 3), pix=pix,
                comp_loo=[round(float(v), 3) for v in loo],
                comp_bprp=[round(float(v), 2) for v in bprp[sel]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=str(HERE / "dss"))
    cache = Path(ap.parse_args().cache)
    fetch(cache)
    use, info = plates(cache)
    t, c, g, bprp, mags = gaia_field(cache)
    sid = np.asarray(t["source_id"])
    it = int(np.where(sid == SOURCE_ID)[0][0])
    tr = transform_normal(g, bprp, mags, it)
    print("normal magnitudes from the colour transformation:", tr)
    sep = c.separation(c[it]).arcsec
    neigh = [dict(source_id=int(sid[k]), sep_arcsec=round(float(sep[k]), 1), g=round(float(g[k]), 2))
             for k in np.argsort(sep) if 0 < sep[k] < 30]
    print(f"target G {g[it]:.2f} BP-RP {bprp[it]:.2f}; synthetic B {mags['b'][it]:.3f} V {mags['v'][it]:.3f} "
          f"R {mags['r'][it]:.3f} I {mags['i'][it]:.3f}")
    print("Gaia DR3 neighbours within 30 arcsec:", neigh)
    iso = np.ones(len(t), bool)
    a1, a2, _, _ = c.search_around_sky(c, 15 * u.arcsec)
    for a, b in zip(a1, a2):
        if a != b and g[b] < g[a] + 4:
            iso[a] = False
    out = dict(target=dict(source_id=SOURCE_ID, g=round(float(g[it]), 3), bp_rp=round(float(bprp[it]), 3),
                           normal={b: round(float(mags[b][it]), 3) for b in "bvri"},
                           normal_from_colour_transformation=tr,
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
        tm = Time(d[:10])
        c = at_epoch(t, float(tm.decimalyear))
        x, y = w.world_to_pixel(c[it])
        yi, xi = int(round(float(y))), int(round(float(x)))
        peak = float(img[yi - 2:yi + 3, xi - 2:xi + 3].max())
        a8 = phot_plate(img, w, c, mags, bprp, it, band, iso, 8.0, (20, 30))
        a6 = phot_plate(img, w, c, mags, bprp, it, band, iso, 6.0, (20, 30))
        cen = centroid_offset(img, w, c[it], a8["pix"])
        rec = dict(centroid_offset_arcsec=cen, series=series, plate=pid, date_obs=d, decimalyear=round(float(tm.decimalyear), 3),
                   mjd=float(tm.mjd), band=band.upper(), emulsion=emul, filter=filt,
                   pixel_arcsec=round(a8.pop("pix"), 3), peak_over_plate_max=round(peak / float(img.max()), 3),
                   **a8, check_6arcsec=dict(dmag=a6["dmag"], dmag_err=a6["dmag_err"], n_comp=a6["n_comp"]))
        out["plates"][name] = rec
        rows.append(rec)
        print(f"{series:8s} {d} plate {pid}: {band.upper()} = {rec['plate_mag']:.2f}, dmag {a8['dmag']:+.3f} +/- "
              f"{a8['dmag_err']:.3f} (6\": {a6['dmag']:+.3f} +/- {a6['dmag_err']:.3f}); {a8['n_comp']} comps, "
              f"{a8['n_comp_fainter']} fainter; peak/max {rec['peak_over_plate_max']:.2f}")
    (HERE / "dss_plates.json").write_text(json.dumps(out, indent=1))
    with open(HERE / "dss_plates.csv", "w") as f:
        f.write("series,plate,date_obs,decimalyear,band,normal_mag,plate_mag,dmag,dmag_err,n_comp,"
                "n_comp_fainter,dmag_6arcsec,dmag_err_6arcsec,peak_over_plate_max\n")
        for r in rows:
            f.write(f"{r['series']},{r['plate']},{r['date_obs']},{r['decimalyear']},{r['band']},{r['normal_mag']},"
                    f"{r['plate_mag']},{r['dmag']},{r['dmag_err']},{r['n_comp']},{r['n_comp_fainter']},"
                    f"{r['check_6arcsec']['dmag']},{r['check_6arcsec']['dmag_err']},{r['peak_over_plate_max']}\n")


if __name__ == "__main__":
    main()
