"""Public DECam InstCal exposures whose field holds ELS25A's predicted place (NOIRLab Astro Data Archive).

The path from 2012-09 (DECam start) to 2025-10 is cut into 120-day windows; for each window one archive search
(advanced-search API: instrument decam, proc_type instcal, prod_type image, caldat in the window, field centre in a
box around the window's path +-1.15 deg) lists the exposures; an exposure is kept when its filter is g, r, i, z or Y,
it is public by today, and the predicted place at its own time is within 1.1 deg of its centre (DECam field radius).
One entry per exposure (re-processings merged). Writes OUT.json with the predicted V of each.

python decam_coverage.py TRACK.npz OUT.json
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
import requests
from astropy.time import Time
sys.path.insert(0, str(Path(__file__).resolve().parent))
from els_track import NTrack

ADV = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=50000"
FIELD_R = 1.1
WIN = 120.0


def radec(tr, mjd):
    u = tr.clones(np.atleast_1d(mjd), 0)[0]
    return np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360, np.degrees(np.arcsin(u[:, 2]))


def main(track, out):
    tr = NTrack(track, stn="W84")
    today = time.strftime("%Y-%m-%d")
    keep, nq = {}, 0
    for lo in np.arange(Time("2012-09-01").mjd, Time("2025-10-01").mjd, WIN):
        hi = lo + WIN
        ra, de = radec(tr, np.arange(lo, hi + 1, 5.0))
        dra = (ra - ra[0] + 180) % 360 - 180
        pad = FIELD_R / math.cos(math.radians(min(89, abs(de).max() + FIELD_R)))
        body = dict(outfields=["md5sum", "archive_filename", "ra_center", "dec_center", "dateobs_center", "exposure",
                               "ifilter", "release_date", "proposal"],
                    search=[["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"],
                            ["caldat", Time(lo - 1, format="mjd").iso[:10], Time(hi + 1, format="mjd").iso[:10]],
                            ["ra_center", float((ra[0] + dra.min() - pad) % 360), float((ra[0] + dra.max() + pad) % 360)],
                            ["dec_center", float(de.min() - FIELD_R), float(de.max() + FIELD_R)]])
        rows = requests.post(ADV, json=body, timeout=600).json()[1:]
        nq += 1
        for r in rows:
            band = (r.get("ifilter") or "?")[:1]
            if band not in "grizY" or (r.get("release_date") or "9999") > today:
                continue
            m = Time(r["dateobs_center"].replace("Z", ""), scale="utc").mjd
            if not lo <= m < hi:
                continue
            pa, pd = radec(tr, m)
            c = (math.sin(math.radians(pd[0])) * math.sin(math.radians(r["dec_center"])) +
                 math.cos(math.radians(pd[0])) * math.cos(math.radians(r["dec_center"])) * math.cos(math.radians(pa[0] - r["ra_center"])))
            if math.degrees(math.acos(min(1, c))) > FIELD_R:
                continue
            key = (round(m * 86400), band)
            keep.setdefault(key, dict(file=r["archive_filename"].split("/")[-1], mjd=m, band=band, exptime=r["exposure"],
                                      proposal=r.get("proposal"), V=float(tr.vmag(m)[0])))
        time.sleep(0.5)
    ex = sorted(keep.values(), key=lambda e: e["mjd"])
    years = {}
    for e in ex:
        y = Time(e["mjd"], format="mjd").iso[:4]
        years[y] = years.get(y, 0) + 1
    Path(out).write_text(json.dumps(dict(archive_searches=nq, n_exposures=len(ex), per_year=years, exposures=ex), indent=1))
    print(nq, "searches,", len(ex), "exposures", years)


if __name__ == "__main__":
    main(*sys.argv[1:3])
