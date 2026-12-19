"""Part B robustness: (a) IRSA TAP_SCHEMA tables mentioning spitzer/sha (AOR-level metadata);
(b) SIA2 spitzer_sha within 0.02 deg (72") of the star - any 2009-05-15..2013-12-31 rows at all near the galaxy?"""
import pyvo, json, collections
from astropy.time import Time
RA, DEC = 169.553735, -32.828286
i = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
t = i.run_sync("SELECT table_name, description FROM TAP_SCHEMA.tables WHERE LOWER(table_name) LIKE '%spitzer%' OR LOWER(table_name) LIKE '%sha%' OR LOWER(description) LIKE '%aor%'").to_table()
tabs = [(str(a), str(b)[:100]) for a, b in t]
for x in tabs: print(x)
s = pyvo.dal.SIA2Service("https://irsa.ipac.caltech.edu/SIA")
r = s.search(pos=(RA, DEC, 0.02), collection="spitzer_sha").to_table()
d = collections.Counter()
for x in r:
    m = float(x["t_min"])
    if 54966 <= m <= 56658: d[(Time(m, format="mjd").iso[:10], str(x["instrument_name"]), str(x["proposal_id"]), str(x["target_name"]))] += 1
print("rows within 72\":", len(r), "warm-window rows:", sum(d.values()))
for k, v in sorted(d.items()): print(k, v)
json.dump(dict(tap_tables=tabs, sia_72arcsec_rows=len(r), warm_window_within_72arcsec={" | ".join(k): v for k, v in d.items()}), open("spitzer_warm_check2.json", "w"), indent=1)
