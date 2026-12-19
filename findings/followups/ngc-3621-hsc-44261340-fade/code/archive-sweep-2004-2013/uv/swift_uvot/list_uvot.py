"""List every Swift observation with UVOT exposure within 12' of HSC 44261340 (HEASARC swiftmastr via TAP)."""
import requests, io
from astropy.table import Table
q = """SELECT obsid, name, ra, dec, start_time, uvot_exposure, xrt_exposure,
 DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',169.553735,-32.828286))*60 AS sep_arcmin
 FROM swiftmastr WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',169.553735,-32.828286,0.2))=1
 ORDER BY start_time"""
r = requests.get("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=q), timeout=120)
t = Table.read(io.BytesIO(r.content), format="votable")
t.write("swiftmastr.csv", overwrite=True)
from astropy.time import Time
for row in t:
    print(row["obsid"], row["name"], Time(row["start_time"], format="mjd").iso[:16], row["uvot_exposure"], round(float(row["sep_arcmin"]), 2))
print(len(t))
