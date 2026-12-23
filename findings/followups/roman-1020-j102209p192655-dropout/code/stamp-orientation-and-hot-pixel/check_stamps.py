#!/usr/bin/env python3
"""Orientation of the finding's Roman stamps, and the origin of the two dots near the source.

    pip install numpy scipy matplotlib pillow astropy asdf roman_datamodels gwcs lz4 s3fs
    python3 check_stamps.py OUTPUT_DIR        (run from the repository root; about 2 minutes, streams public files)

Reads the public STScI bucket s3://stpubdata/roman/public/1020 (no credentials). Pixel numbers are zero-based (x, y).
Neighbour positions in legacy_neighbours.csv: Legacy Surveys DR10 Tractor sources with z flux above 0.3 nanomaggies.
Writes results.json and dots_explained.webp.
"""
import csv, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PID = "roman-1020-j102209p192655-dropout"
RA, DEC = 155.541465, 19.448629
COSD = np.cos(np.radians(DEC))
BANDS = ["f213", "f062", "f106", "f129", "f158", "f184", "f087"]          # in order of observation
HOT = (2893, 3645)                                                       # detector WFI01
ROOT = "stpubdata/roman/public/1020/"
DO_NOT_USE, HOT_FLAG = 1, 2048


def read(path):
    import asdf, roman_datamodels, s3fs                                   # noqa: F401 (registers the Roman tags)
    fs = s3fs.S3FileSystem(anon=True)
    f = fs.open(ROOT + path, block_size=8 * 2**20, cache_type="readahead")
    return asdf.open(f, lazy_load=True, memmap=False)["roman"]


def offsets(wcs, x0, x1, y0, y1):
    yy, xx = np.mgrid[y0:y1, x0:x1].astype(float)
    ra, dec = wcs(xx, yy, with_bounding_box=False)
    return (ra - RA) * COSD * 3600, (dec - DEC) * 3600                    # east, north of the target, arcsec


def level2(job):
    """Cutout of one exposure around the hot pixel with its sky offsets."""
    i, exposure = job
    name = f"r010200300200100{i + 1}001_{exposure:04d}_wfi01_{BANDS[i]}"
    wcs = read(f"L2/{name}_wcs.asdf")["wcs_l2"]
    r = read(f"L2/{name}_cal.asdf")
    x0, x1, y0, y1 = HOT[0] - 60, HOT[0] + 90, HOT[1] - 60, HOT[1] + 60
    data, dq = np.array(r["data"][y0:y1, x0:x1]), np.array(r["dq"][y0:y1, x0:x1])
    east, north = offsets(wcs, x0, x1, y0, y1)
    extra = {}
    if exposure == 4:                                                     # the same sky as the dots, on other pixels
        u0, u1, v0, v1 = 990, 1110, 3605, 3725
        z = np.where(np.array(r["dq"][v0:v1, u0:u1]) & DO_NOT_USE, np.nan, np.array(r["data"][v0:v1, u0:u1]))
        extra["sky"] = dict(zip("ENz", (*offsets(wcs, u0, u1, v0, v1), z)))
    return dict(extra, name=name, data=data, dq=dq, E=east, N=north, ix=HOT[0] - x0, iy=HOT[1] - y0,
                start=r["meta"]["exposure"]["start_time"].isot, version=str(r["meta"]["calibration_software_version"]))


def level3(job):
    i, cell = job
    name = f"r01020_p_v0300200100{i + 1}001_{cell}_{BANDS[i]}"
    r = read(f"L3/{name}_coadd.asdf")
    x, y = r["meta"]["wcs"].invert(RA, DEC, with_bounding_box=False)
    x, y, h = int(round(float(x))), int(round(float(y))), 500
    data = np.array(r["data"][y - h:y + h + 1, x - h:x + h + 1])
    east, north = offsets(r["meta"]["wcs"], x - h, x + h + 1, y - h, y + h + 1)
    return dict(name=name, data=data, E=east, N=north, version=str(r["meta"]["calibration_software_version"]))


def standard(d):
    m = np.nanmedian(d)
    return (d - m) / (1.4826 * np.nanmedian(abs(d - m)))


def sampler(o):
    """Coadd value at any (east, north), using the file's own WCS."""
    from scipy.ndimage import map_coordinates
    h, w = o["E"].shape
    c = (h // 2, w // 2)
    J = np.array([[(o["E"][c[0], -1] - o["E"][c[0], 0]) / (w - 1), (o["E"][-1, c[1]] - o["E"][0, c[1]]) / (h - 1)],
                  [(o["N"][c[0], -1] - o["N"][c[0], 0]) / (w - 1), (o["N"][-1, c[1]] - o["N"][0, c[1]]) / (h - 1)]])
    K = np.linalg.inv(J)
    d = np.nan_to_num(o["data"])

    def at(E, N, clip=None):
        dE, dN = E - o["E"][c], N - o["N"][c]
        x, y = c[1] + K[0, 0] * dE + K[0, 1] * dN, c[0] + K[1, 0] * dE + K[1, 1] * dN
        return map_coordinates(d if clip is None else np.clip(d, *clip), [y, x], order=1)
    return at


def stamp(band):
    from PIL import Image
    return np.asarray(Image.open(f"findings/assets/{PID}/{band}.webp").convert("L")).astype(float)


def stamp_orientation(band, coadd):
    """Correlate the published stamp with the coadd it was cut from, for the four possible mirrorings."""
    im = -stamp(band)
    n = im.shape[0]
    t = 2.25 - (np.arange(n) + 0.5) / n * 4.5
    E, N = np.meshgrid(t, t)                                              # as labelled: north up, east left
    at, clip = sampler(coadd), np.nanpercentile(coadd["data"], [1, 99.5])
    keep = np.hypot(E, N) > 0.5                                           # the central source is symmetric: leave it out
    out = {}
    for label, e, s in (("north_up_east_left", 1, 1), ("south_up_east_left", 1, -1), ("north_up_east_right", -1, 1), ("south_up_east_right", -1, -1)):
        out[label] = round(float(np.corrcoef(im[keep], at(e * E, s * N, clip)[keep])[0, 1]), 3)
    return out


def neighbours(coadd):
    """Do Legacy Surveys sources land on Roman sources, as the coadd WCS stands and with north and south swapped?"""
    at, rows = sampler(dict(coadd, data=standard(coadd["data"]))), []
    g = np.linspace(-0.2, 0.2, 9)
    gx, gy = np.meshgrid(g, g)
    for r in csv.DictReader(open(os.path.join(HERE, "legacy_neighbours.csv"))):
        E, N = (float(r["ra_deg"]) - RA) * COSD * 3600, (float(r["dec_deg"]) - DEC) * 3600
        if max(abs(E), abs(N)) < 27:
            rows.append(dict(east=round(E, 2), north=round(N, 2), roman=round(float(at(E + gx, N + gy).mean()), 1),
                             roman_if_north_south_swapped=round(float(at(E + gx, -N + gy).mean()), 1)))
    return sorted(rows, key=lambda q: np.hypot(q["east"], q["north"]))


def figure(old, single, new, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(4, 7, figsize=(19, 11.6))
    for i, b in enumerate(BANDS):
        s = single[i]
        e, n = s["E"][s["iy"], s["ix"]], s["N"][s["iy"], s["ix"]]
        ax[0, i].imshow(stamp(b), cmap="gray", extent=(2.25, -2.25, -2.25, 2.25))
        ax[0, i].set_title(f"{b.upper()}  {s['start'][11:16]} UT", fontsize=13)
        for a, o in zip(ax[1:, i], (old[i], s, new[i])):
            z = standard(o["data"].astype(float))
            if o is s:
                z = np.where(o["dq"] & DO_NOT_USE, np.nan, z)
                a.set_facecolor("#e8a33d")
            a.pcolormesh(o["E"], o["N"], np.ma.masked_invalid(z), cmap="gray_r", vmin=-3, vmax=8, shading="nearest", rasterized=True)
        for a, sign in zip(ax[:, i], (-1, 1, 1, 1)):
            a.plot(e, sign * n, "o", mfc="none", mec="red", ms=24, mew=1.4)
            a.set(xlim=(2.25, -2.25), ylim=(-2.25, 2.25), xticks=[], yticks=[], aspect="equal")
    for a, t in zip(ax[:, 0], ("Finding's stamp\n(south is up)", f"Same coadd,\nnorth up (v{old[0]['version']})",
                               "Single exposure 3\norange = flagged bad", f"Reprocessed coadd,\nnorth up (v{new[0]['version']})")):
        a.set_ylabel(t, fontsize=13)
    fig.suptitle(f'The two dots follow one hot detector pixel, WFI01 {HOT}. Red circle: where that pixel looked in each exposure. Panels 4.5" wide, east left, in time order.', fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=72, pil_kwargs=dict(quality=60, method=6))


def main(out):
    os.makedirs(out, exist_ok=True)
    k = range(7)
    with ProcessPoolExecutor(12) as ex:
        old = ex.map(level3, [(i, "156p18x71y47") for i in k])
        new = ex.map(level3, [(i, "156p18x53y71") for i in k])
        single = ex.map(level2, [(i, 3) for i in k])
        other = ex.map(level2, [(i, 4) for i in k] + [(4, 1), (4, 2), (1, 1)])
        old, new, single, other = map(list, (old, new, single, other))
    res = dict(neighbours_f158=neighbours(new[4]), bands={}, hot_pixel_elsewhere=[])
    for i, b in enumerate(BANDS):
        s = single[i]
        p = (s["iy"], s["ix"])
        e, n = float(s["E"][p]), float(s["N"][p])
        row = dict(start_utc=s["start"], hot_pixel_east=round(e, 3), hot_pixel_north=round(n, 3), hot_pixel_flags=int(s["dq"][p]),
                   flagged_hot_and_unusable=bool(s["dq"][p] & DO_NOT_USE and s["dq"][p] & HOT_FLAG), stamp_correlation=stamp_orientation(b, old[i]))
        sky = other[i]["sky"]
        for key, o in (("old_coadd", old[i]), ("reprocessed_coadd", new[i]), ("exposure4", dict(sky, data=sky["z"]))):
            near = np.hypot(o["E"] - e, o["N"] - n) < 0.25
            row[key + "_peak_sigma"] = round(float(np.nanmax(standard(o["data"].astype(float))[near])), 1)
        res["bands"][b] = row
    for o in other:
        p = (o["iy"], o["ix"])
        res["hot_pixel_elsewhere"].append(dict(exposure=o["name"], arcsec_from_target=round(float(np.hypot(o["E"][p], o["N"][p])), 1),
                                               value_sigma=round(float(standard(o["data"].astype(float))[p]), 0), flags=int(o["dq"][p])))
    a, z = res["bands"][BANDS[0]], res["bands"][BANDS[-1]]
    res["hot_pixel_shift_arcsec"] = round(float(np.hypot(z["hot_pixel_east"] - a["hot_pixel_east"], z["hot_pixel_north"] - a["hot_pixel_north"])), 3)
    res["versions"] = dict(old_coadd=old[0]["version"], reprocessed_coadd=new[0]["version"], single_exposures=single[0]["version"])
    with open(os.path.join(out, "results.json"), "w", newline="\n") as f:
        json.dump(res, f, indent=1)
    figure(old, single, new, os.path.join(out, "dots_explained.webp"))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
