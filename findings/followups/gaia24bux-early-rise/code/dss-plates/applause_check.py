"""How deep do the APPLAUSE DR4 plates (German plate archives) reach at Gaia24bux?

Lists every APPLAUSE DR4 astrometric solution whose field contains the star (centre within half the
smaller field size), with its photometric calibration limit, and writes applause_plates.json.

    uv run --no-project -q --with pyvo,numpy python applause_check.py
"""

import json
from pathlib import Path

import numpy as np
import pyvo
from astropy.coordinates import SkyCoord

HERE = Path(__file__).resolve().parent
RA, DEC = 347.4182, 62.4830

tap = pyvo.dal.TAPService("https://www.plate-archive.org/tap")
t = tap.search(f"""SELECT s.plate_id, s.archive_id, s.solution_num, s.fov1, s.fov2, s.ra_icrs, s.dec_icrs,
    p.plate_mag_lim FROM applause_dr4.solution s LEFT JOIN applause_dr4.phot_calib p
    ON s.scan_id = p.scan_id AND s.solution_num = p.solution_num
    WHERE 1 = CONTAINS(POINT('ICRS', s.ra_icrs, s.dec_icrs), CIRCLE('ICRS', {RA}, {DEC}, 6.0))""").to_table()
sep = SkyCoord(t["ra_icrs"], t["dec_icrs"], unit="deg").separation(SkyCoord(RA, DEC, unit="deg")).deg
cover = sep < 0.5 * np.minimum(np.asarray(t["fov1"], float), np.asarray(t["fov2"], float))
lim = np.ma.filled(t["plate_mag_lim"][cover].astype(float), np.nan)
ids = sorted(set(int(i) for i in t["plate_id"][cover]))
yr = {}
if ids:
    e = tap.search("SELECT plate_id, year_mid FROM applause_dr4.exposure WHERE plate_id IN ("
                   + ",".join(map(str, ids)) + ")").to_table()
    yr = {int(a): float(b) for a, b in zip(e["plate_id"], np.ma.filled(e["year_mid"].astype(float), np.nan))}
years = np.array([v for v in yr.values() if np.isfinite(v)])
out = dict(n_solutions_covering=int(cover.sum()), n_plates_covering=len(ids),
           max_plate_mag_lim=None if not np.isfinite(lim).any() else round(float(np.nanmax(lim)), 2),
           median_plate_mag_lim=None if not np.isfinite(lim).any() else round(float(np.nanmedian(lim)), 2),
           year_range=None if years.size == 0 else [round(float(years.min()), 1), round(float(years.max()), 1)])
print(out)
(HERE / "applause_plates.json").write_text(json.dumps(out, indent=1))
