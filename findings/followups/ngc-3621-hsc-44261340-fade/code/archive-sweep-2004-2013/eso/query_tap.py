"""Re-query ESO TAP: (1) all dp_cat (incl. ACQUISITION/CALIB) raw frames near target in 2004.4-2013.0;
(2) ISAAC frames of 072.D-0129 and 090.D-0417 by date; (3) ivoa.ObsCore products containing the point."""
import pyvo, numpy as np
from astropy.time import Time
RA, DEC = 169.553735, -32.828286
tap = pyvo.dal.TAPService("https://archive.eso.org/tap_obs")
q = f"""SELECT dp_id, instrument, date_obs, exposure, filter_path, dp_cat, dp_type, dp_tech, ra, dec, object, prog_id
 FROM dbo.raw WHERE ra BETWEEN {RA-0.3} AND {RA+0.3} AND dec BETWEEN {DEC-0.25} AND {DEC+0.25}
 AND dp_cat <> 'SCIENCE' AND date_obs BETWEEN '2004-05-26' AND '2013-01-02'"""
t = tap.search(q, maxrec=100000).to_table(); t.write("raw_nonscience_window.csv", overwrite=True)
import collections
c = collections.Counter((r["instrument"], r["dp_cat"], r["dp_type"], r["prog_id"], str(r["date_obs"])[:10]) for r in t)
for k, v in sorted(c.items()): print("NONSCI", k, v)
for p in ["072.D-0129(A)", "090.D-0417(A)"]:
    t2 = tap.search(f"SELECT date_obs, filter_path, dp_cat, object, ra, dec FROM dbo.raw WHERE prog_id='{p}'", maxrec=100000).to_table()
    c2 = collections.Counter((str(r["date_obs"])[:10], str(r["filter_path"]), r["dp_cat"], r["object"]) for r in t2)
    for k, v in sorted(c2.items()): print(p, k, v)
p3 = tap.search(f"""SELECT obs_collection, instrument_name, dataproduct_type, t_min, t_max, em_min, em_max, obs_id, dp_id, s_fov, abmaglim
 FROM ivoa.ObsCore WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), s_region)=1""", maxrec=20000).to_table()
p3.write("phase3_contains.csv", overwrite=True)
for r in p3:
    if np.ma.is_masked(r["t_min"]): print("P3 masked t_min", r["obs_collection"], r["dataproduct_type"]); continue
    print("P3", r["obs_collection"], r["instrument_name"], r["dataproduct_type"], Time(r["t_min"], format="mjd").decimalyear.round(3), r["em_min"], r["abmaglim"])
# products intersecting a small circle (to catch footprints the point may sit on the edge of)
p4 = tap.search(f"""SELECT obs_collection, instrument_name, dataproduct_type, t_min, dp_id FROM ivoa.ObsCore
 WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.003), s_region)=1 AND t_min BETWEEN 53151 AND 56294""", maxrec=20000).to_table()
print("P3 window intersect-circle rows:", len(p4)); print(p4)
