"""Part B: confirm no warm-mission (2009-05-15 .. 2013-12-31) Spitzer epoch covers the star.
(1) Re-run SIA2 spitzer_sha at the position (all levels) and list every distinct observing date per instrument.
(2) Query the SHA DataService (VO SIAP of level-1 BCDs and level-2 PBCDs) and list AORs/dates/programmes."""
import pyvo, requests, io, json, collections, numpy as np
from astropy.time import Time
from astropy.io.votable import parse_single_table
RA, DEC = 169.553735, -32.828286
out = {}
s = pyvo.dal.SIA2Service("https://irsa.ipac.caltech.edu/SIA")
r = s.search(pos=(RA, DEC, 0.0003), collection="spitzer_sha").to_table()
d = collections.defaultdict(set)
for x in r:
    d[str(x["instrument_name"])].add((Time(float(x["t_min"]), format="mjd").iso[:10], str(x["proposal_id"]), str(x["proposal_title"])[:60]))
out["sia2_dates"] = {k: sorted(v) for k, v in d.items()}
warm = [x for x in r if 54966 <= float(x["t_min"]) <= 56658]
out["sia2_rows_total"] = len(r); out["sia2_rows_in_warm_window_2009-05-15_2013-12-31"] = len(warm)
for ds in ("ivo://irsa.ipac.caltech.edu/spitzer.level1", "ivo://irsa.ipac.caltech.edu/spitzer.level2"):
    u = "https://sha.ipac.caltech.edu/applications/Spitzer/SHA/servlet/DataService"
    try:
        q = requests.get(u, params=dict(RA=RA, DEC=DEC, SIZE=0.0003, VERB=3, DATASET=ds), timeout=600)
        t = parse_single_table(io.BytesIO(q.content)).to_table()
        cols = t.colnames
        dc = [c for c in cols if c.lower() in ("begintime", "scet", "date_obs", "dateobs", "starttime")]
        ac = [c for c in cols if c.lower() in ("reqkey", "aorkey")]
        pc = [c for c in cols if c.lower() in ("progid", "programid", "progname")]
        ic = [c for c in cols if c.lower() in ("wavelength", "instrument", "modedisplayname", "filetype")]
        rows = sorted(set(tuple(str(x[c])[:19] for c in ac + dc[:1] + pc + ic) for x in t))
        out[ds] = dict(n=len(t), columns=cols, distinct=rows)
        print(ds, len(t), cols)
    except Exception as e:
        out[ds] = f"ERR {e}"[:300]; print(ds, out[ds])
print(json.dumps({k: v for k, v in out.items()}, indent=1, default=str)[:6000])
json.dump(out, open("spitzer_warm_check.json", "w"), indent=1, default=str)
