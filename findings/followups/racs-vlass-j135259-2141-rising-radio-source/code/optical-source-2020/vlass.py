"""VLASS photometry and astrometry of J135259-2141 with field sources, from the public Quick Look images.

Usage: python vlass.py WORKDIR     (downloads about 330 MB of images and 1 MB of Legacy cutouts into WORKDIR)
Writes vlass_flux.csv, vlass_field.csv, vlass_ties.csv and vlass_results.json next to this script.
"""
import csv, json, os, re, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.wcs import WCS
from photutils.detection import DAOStarFinder
from scipy.ndimage import maximum_filter
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
OUT = os.path.dirname(os.path.abspath(__file__))
P = (208.24703673, -21.69317152)                       # position used in the original finding
GAL = (208.24734829, -21.69333564)                     # Legacy DR10 Tractor centre of the galaxy
CORE = SkyCoord("13h54m11.490703s", "-21d23m12.12779s")  # RFC 2026d position of the quasar J1354-2123
EPOCHS, TILES = ("1.2", "2.2", "3.2"), ("J135208-213000", "J135625-213000")
CADC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/"


def fetch(work):
    def one(a):
        e, t = a
        name = f"{work}/{e}_{t}.fits"
        if os.path.exists(name):
            return
        o = f"VLASS{e}.T05t21.{t}"
        links = requests.get(CADC + "caom2ops/datalink", params={"ID": f"ivo://cadc.nrc.ca/VLASS?{o}/{o}.quicklook"}, timeout=60).text
        uri = [x for x in set(re.findall(r"nrao:VLASS/[^<&\"\s]+?tt0\.subim\.fits", links))][0]
        r = requests.get(CADC + "raven/files/" + uri, timeout=300)
        r.raise_for_status()
        open(name, "wb").write(r.content)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(one, [(e, t) for e in EPOCHS for t in TILES]))


def load(path):
    h = fits.open(path)[0]
    hd = h.header
    return dict(d=np.squeeze(h.data).astype(float) * 1e3, w=WCS(hd).celestial, px=abs(hd["CDELT2"]) * 3600,
                beam=(hd["BMAJ"] * 3600, hd["BMIN"] * 3600, hd["BPA"]), date=hd["DATE-OBS"])


def gauss(dx, dy, a, x0, y0, maj, mn, pa):
    p = np.radians(pa)
    u = (dx - x0) * np.sin(p) + (dy - y0) * np.cos(p)
    v = (dx - x0) * np.cos(p) - (dy - y0) * np.sin(p)
    return a * np.exp(-4 * np.log(2) * ((u / maj) ** 2 + (v / mn) ** 2))


def stamp(im, ra, de, rad):
    x, y = (float(q) for q in im["w"].all_world2pix(ra, de, 0))
    ix, iy, r = round(x), round(y), int(rad / im["px"])
    if min(ix, iy) < r or ix + r >= im["d"].shape[1] or iy + r >= im["d"].shape[0]:
        return None
    s = im["d"][iy - r:iy + r + 1, ix - r:ix + r + 1]
    if not np.isfinite(s).all():
        return None
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    return s, -(xx - (x - ix)) * im["px"], (yy - (y - iy)) * im["px"]     # offsets east and north, arcsec


def fit(im, ra, de, mode="beam", rad=5):
    """mode: forced (beam shape, fixed position), beam (beam shape, free position), free (free Gaussian)."""
    q = stamp(im, ra, de, rad)
    if q is None:
        return None
    s, dx, dy = q
    b, r = im["beam"], np.hypot(dx, dy)
    m = r <= rad
    if mode == "forced":
        g = gauss(dx, dy, 1, 0, 0, *b)[m]
        return dict(A=float(g @ s[m] / (g @ g)))
    k = np.unravel_index(np.argmax(np.where(r < 2.5, s, -1e9)), s.shape)
    p0 = [s[k], dx[k], dy[k]] + (list(b) if mode == "free" else [])
    p = least_squares(lambda p: (gauss(dx, dy, p[0], p[1], p[2], *(p[3:6] if mode == "free" else b)) - s)[m], p0).x
    out = dict(A=float(p[0]), x=float(p[1]), y=float(p[2]), pixel=float(s[k]))
    if mode == "free":
        out.update(maj=float(max(abs(p[3:5]))), min=float(min(abs(p[3:5]))), I=float(p[0] * abs(p[3] * p[4]) / b[0] / b[1]))
    return out


def rms(im, ra, de):
    v = stamp(im, ra, de, 60)[0]
    return float(1.4826 * np.median(abs(v - np.median(v))))


def find(im):
    d = im["d"]
    g = 1.4826 * np.nanmedian(abs(d))
    out = []
    for y, x in zip(*np.nonzero((maximum_filter(d, 9) == d) & (d > 6 * g))):
        b = d[max(0, y - 60):y + 61, max(0, x - 60):x + 61]
        r = 1.4826 * np.nanmedian(abs(b - np.nanmedian(b)))
        if d[y, x] < 6.5 * r:
            continue
        ra, de = (float(q) for q in im["w"].all_pix2world(x, y, 0))
        c, f = fit(im, ra, de), fit(im, ra, de, "free")
        if c and f and f["maj"] < 1.5 * im["beam"][0]:
            out.append((ra + c["x"] / 3600 / np.cos(np.radians(de)), de + c["y"] / 3600, c["A"], f["A"], f["I"], f["maj"], f["min"], r))
    return out


def core(im):
    """Quasar core next to its brighter lobe 5 arcsec north: two beams plus one free Gaussian."""
    s, dx, dy = stamp(im, CORE.ra.deg, CORE.dec.deg, 9)
    b, m = im["beam"], np.hypot(dx, dy) < 9
    f = lambda p: (gauss(dx, dy, *p[:3], *b) + gauss(dx, dy, *p[3:9]) + gauss(dx, dy, *p[9:12], *b) - s)[m]
    p = least_squares(f, [45, 0, 0, 130, -.6, 5, b[0] * 1.1, b[1] * 1.2, b[2], 8, -.2, 2.5]).x
    return dict(core_mJy=round(p[0], 1), dx=round(p[1], 3), dy=round(p[2], 3), lobe_mJy=round(p[3], 1), lobe_dx=round(p[4], 2), lobe_dy=round(p[5], 2))


def optical(work, src):
    """Nearest optical source within 1.5 arcsec of each radio source, from Legacy DR10 cutouts."""
    def one(i):
        n = f"{work}/tie_{src[i][0]:.5f}_{src[i][1]:.5f}.fits"
        for k in range(6):
            if os.path.exists(n):
                break
            try:
                r = requests.get("https://www.legacysurvey.org/viewer/fits-cutout", timeout=40, params=dict(
                    ra=src[i][0], dec=src[i][1], layer="ls-dr10", pixscale=0.262, size=60, bands="griz"))
                if r.ok and r.content[:6] == b"SIMPLE":
                    open(n, "wb").write(r.content)
            except requests.RequestException:
                pass
            time.sleep(2 * k)
        if not os.path.exists(n):
            return "missing"
        h = fits.open(n)[0]
        w = WCS(h.header).celestial
        for band in (1, 2, 3):
            d = h.data[band].astype(float)
            if not d.any():
                continue
            _, md, sd = sigma_clipped_stats(d)
            k = DAOStarFinder(threshold=5 * sd, fwhm=4.5, sharplo=0, sharphi=2, roundlo=-1.5, roundhi=1.5)(d - md)
            if k is None:
                continue
            c = [("xcentroid", "ycentroid"), ("x_centroid", "y_centroid")]["x_centroid" in k.colnames]
            ra, de = w.all_pix2world(k[c[0]], k[c[1]], 0)
            s = np.hypot((ra - src[i][0]) * np.cos(np.radians(src[i][1])), de - src[i][1]) * 3600
            j = int(np.argmin(s))
            if s[j] < 1.5:
                return float(ra[j]), float(de[j]), "griz"[band]
        return None
    with ThreadPoolExecutor(2) as ex:
        return list(ex.map(one, range(len(src))))


def main(work):
    os.makedirs(work, exist_ok=True)
    fetch(work)
    im = {(e, t): load(f"{work}/{e}_{t}.fits") for e in EPOCHS for t in TILES}
    tgt = SkyCoord(*P, unit="deg")
    res, flux = {}, []
    # field sources, all fitted at the positions found in epoch 2.2
    cat = {e: [r + (t,) for t in TILES for r in find(im[(e, t)])] for e in EPOCHS}
    field = []
    for r in cat["2.2"]:
        b = im[("2.2", r[-1])]["beam"]
        if r[2] / r[7] < 12 or r[5] > 1.35 * b[0] or r[6] > 1.5 * b[1]:
            continue
        row = []
        for e in EPOCHS:
            c, f = fit(im[(e, r[-1])], r[0], r[1], rad=4), fit(im[(e, r[-1])], r[0], r[1], "free")
            row += [c["A"], f["I"], c["pixel"]] if c and f else [np.nan] * 3
        sep = SkyCoord(r[0], r[1], unit="deg").separation(tgt).deg
        if np.isfinite(row).all() and sep > 0.01:
            field.append([r[0], r[1], sep] + row)
    field = np.array(field)
    scale = {}
    for i, e in enumerate(EPOCHS):
        x = field[:, 3 + 3 * i] / field[:, 6]
        g = (x > 0.5) & (x < 1.6)
        md = float(np.median(x[g]))
        sc = float(1.4826 * np.median(abs(x[g] - md)))
        scale[e] = dict(ratio_to_2_2=round(md, 3), err=round(1.25 * sc / g.sum() ** .5, 3), scatter=round(sc, 3), n=int(g.sum()))
    ip = field[:, 7] / field[:, 6], field[:, 10] / field[:, 9]
    res["field_scale"] = scale
    res["field_integrated_over_beamfit"] = {e: [round(float(q), 2) for q in np.percentile(x, [16, 50, 84])] for e, x in zip(("2.2", "3.2"), ip)}
    res["field_beamfit_over_brightest_pixel"] = {e: round(float(np.median(field[:, 3 + 3 * i] / field[:, 5 + 3 * i])), 3) for i, e in enumerate(EPOCHS)}
    rng = np.random.default_rng(1)
    for e in EPOCHS:
        m = im[(e, TILES[0])]
        nul = [fit(m, P[0] + a / 3600 / np.cos(np.radians(P[1])), P[1] + b / 3600, "forced")["A"]
               for a, b in rng.uniform(-240, 240, (500, 2)) if np.hypot(a, b) > 15]
        c, f, fo = fit(m, *P), fit(m, *P, "free"), fit(m, *P, "forced")["A"]
        k = 1 / scale[e]["ratio_to_2_2"]
        det = fo > 5 * rms(m, *P)
        flux.append(dict(epoch=e, date=m["date"][:10], beam_maj=round(m["beam"][0], 2), beam_min=round(m["beam"][1], 2),
                         rms=round(rms(m, *P), 3), null_scatter=round(float(np.std(nul)), 3), forced=round(fo, 3),
                         brightest_pixel=round(c["pixel"], 3) if det else "", beamfit=round(c["A"], 3) if det else "",
                         integrated=round(f["I"], 2) if det else "", beamfit_scaled=round((c["A"] if det else fo) * k, 3),
                         dx=round(c["x"], 3) if det else "", dy=round(c["y"], 3) if det else ""))
    # astrometry
    tie_src = []
    for r in sorted((r for e in EPOCHS for r in cat[e]), key=lambda r: -r[2]):
        c = SkyCoord(r[0], r[1], unit="deg")
        if c.separation(tgt).deg < 1 and c.separation(tgt).arcsec > 30 and all(np.hypot((r[0] - q[0]) * .93, r[1] - q[1]) * 3600 > 3 for q in tie_src):
            tie_src.append(r)
    opt = optical(work, tie_src)
    res["tie_sources"] = dict(radio=len(tie_src), cutout_missing=sum(o == "missing" for o in opt), with_optical=sum(isinstance(o, tuple) for o in opt))
    ties, frame = [], {}
    for e in EPOCHS:
        c = SkyCoord([r[0] for r in cat[e]], [r[1] for r in cat[e]], unit="deg")
        for r, o in zip(tie_src, opt):
            if not isinstance(o, tuple):
                continue
            q = SkyCoord(o[0], o[1], unit="deg")
            s = c.separation(q).arcsec
            j = int(np.argmin(s))
            if s[j] < 1.8 and cat[e][j][2] / cat[e][j][7] > 8:
                ties.append(dict(epoch=e, ra=round(o[0], 6), dec=round(o[1], 6), band=o[2], radio_mJy=round(cat[e][j][2], 2),
                                 sep_deg=round(float(q.separation(tgt).deg), 2),
                                 dx=round(float((c[j].ra - q.ra).arcsec * np.cos(q.dec.rad)), 3), dy=round(float((c[j].dec - q.dec).arcsec), 3)))
        x, y = (np.array([t[k] for t in ties if t["epoch"] == e]) for k in ("dx", "dy"))
        g = np.hypot(x - np.median(x), y - np.median(y)) < 1
        n = int(g.sum())
        frame[e] = dict(n=n, rejected=int((~g).sum()), dx=round(float(x[g].mean()), 3), dy=round(float(y[g].mean()), 3),
                        e_dx=round(float(x[g].std(ddof=1) / n ** .5), 3), e_dy=round(float(y[g].std(ddof=1) / n ** .5), 3),
                        scatter_x=round(float(x[g].std(ddof=1)), 3), scatter_y=round(float(y[g].std(ddof=1)), 3),
                        quasar_core=core(im[(e, TILES[0])]))
    res["frame"] = frame
    gx = (GAL[0] - P[0]) * np.cos(np.radians(P[1])) * 3600
    gy = (GAL[1] - P[1]) * 3600
    pos, wt = [], []
    off = {}
    for fl in flux:
        if fl["dx"] == "":
            continue
        fr = frame[fl["epoch"]]
        x, y = fl["dx"] - fr["dx"], fl["dy"] - fr["dy"]
        stat = np.sqrt(fl["beam_maj"] * fl["beam_min"]) / 2 / (fl["beamfit"] / fl["rms"])
        err = float(np.hypot(stat, max(fr["scatter_x"], fr["scatter_y"])))     # one-source scatter kept as the frame error
        off[fl["epoch"]] = dict(east=round(x - gx, 3), north=round(y - gy, 3), total=round(float(np.hypot(x - gx, y - gy)), 2), stat_err=round(stat, 3), err_per_axis=round(err, 3))
        pos.append((x, y)); wt.append(err ** -2)
    x, y = np.average(pos, axis=0, weights=wt)
    e_r = float(np.sum(wt) ** -.5)
    res["offset_from_tractor_centre"] = off
    res["mean"] = dict(ra=round(P[0] + x / 3600 / np.cos(np.radians(P[1])), 6), dec=round(P[1] + y / 3600, 6), err_per_axis=round(e_r, 3),
                       east=round(x - gx, 3), north=round(y - gy, 3), total=round(float(np.hypot(x - gx, y - gy)), 3))
    for name, rows in (("vlass_flux.csv", flux), ("vlass_ties.csv", ties)):
        with open(f"{OUT}/{name}", "w", newline="") as fh:
            w = csv.DictWriter(fh, rows[0], lineterminator="\n"); w.writeheader(); w.writerows(rows)
    with open(f"{OUT}/vlass_field.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["ra", "dec", "sep_deg"] + [f"{q}_{e}" for e in EPOCHS for q in ("beamfit", "integrated", "pixel")])
        w.writerows([[round(v, 5) if i < 2 else round(v, 3) for i, v in enumerate(r)] for r in field])
    json.dump(res, open(f"{OUT}/vlass_results.json", "w"), indent=1)
    print(json.dumps(res, indent=1)); [print(f) for f in flux]


if __name__ == "__main__":
    main(sys.argv[1])
