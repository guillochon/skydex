"""Static-source check of the precovery positions: Legacy Surveys DR10 Tractor sources (the coadd of all DECam epochs)
within 2" of each measured position, through Data Lab's Query Manager (archive_util.datalab_sql).
A mover leaves no coadd source; a star or galaxy at the position would.

    python static_check.py meas.json [meas2.json ...] out.json
"""
import json
import math
import sys

import archive_util as AU  # noqa: E402

out = []
for f in sys.argv[1:-1]:
    for r in json.load(open(f)):
        if r.get("status") != "measured" or r.get("ra") is None:
            continue
        q = ("SELECT ra, dec, type, mag_g, mag_r, mag_z FROM ls_dr10.tractor WHERE "
             f"q3c_radial_query(ra, dec, {r['ra']:.6f}, {r['dec']:.6f}, {2.0 / 3600})")
        rows = AU.datalab_sql(q)
        seps = [math.hypot((float(x["ra"]) - r["ra"]) * math.cos(math.radians(r["dec"])), float(x["dec"]) - r["dec"]) * 3600
                for x in rows]
        out.append(dict(file=r["file"], ra=r["ra"], dec=r["dec"], n_within_2arcsec=len(rows),
                        nearest_arcsec=min(seps) if seps else None, rows=rows))
        print(r["file"], len(rows), min(seps) if seps else None, flush=True)
json.dump(out, open(sys.argv[-1], "w"), indent=1)
