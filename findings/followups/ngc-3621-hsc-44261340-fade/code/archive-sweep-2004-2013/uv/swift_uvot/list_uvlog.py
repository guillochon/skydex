"""Per-exposure UVOT log (HEASARC swiftuvlog) for all Swift pointings within 0.2 deg of the star."""
import requests, io
from astropy.table import Table
q = """SELECT obsid, name, ra, dec, start_time, stop_time, exposure, filter, operation_mode, window_size, binning, asp_corr, filename
 FROM swiftuvlog WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',169.553735,-32.828286,0.2))=1 ORDER BY start_time"""
r = requests.get("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", QUERY=q), timeout=300)
t = Table.read(io.BytesIO(r.content), format="votable")
t.write("swiftuvlog.csv", overwrite=True)
print(len(t)); print(t[:5])
import collections
c = collections.defaultdict(float)
for row in t:
    if str(row["operation_mode"]).strip().upper().startswith("IMAGE") or True:
        c[(str(row["obsid"]), str(row["filter"]).strip())] += float(row["exposure"])
from astropy.time import Time
fl = collections.defaultdict(float)
for row in t: fl[str(row["filter"]).strip()] += float(row["exposure"])
print(dict(fl))
print(collections.Counter(str(x).strip() for x in t["operation_mode"]))
