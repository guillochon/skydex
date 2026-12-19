"""Step A1: WISE/NEOWISE single-exposure frames covering HSC 44261340 via IRSA SIA2 (collections wise_allsky?/neowiser)."""
import pyvo, numpy as np, collections, sys
from astropy.time import Time
RA, DEC = 169.553735, -32.828286
s = pyvo.dal.SIA2Service("https://irsa.ipac.caltech.edu/SIA")
out = {}
for coll in sys.argv[1:]:
    try:
        r = s.search(pos=(RA, DEC, 0.0003), collection=coll).to_table()
    except Exception as e:
        print(coll, "ERR", str(e)[:200]); continue
    print(coll, len(r))
    if not len(r): continue
    print(set(r["dataproduct_subtype"]), set(r["energy_bandpassname"]), set(r["calib_level"]))
    r.write(f"sia_{coll}.csv", overwrite=True, format="csv")
    sci = r[r["dataproduct_subtype"] == "science"] if "science" in set(r["dataproduct_subtype"]) else r
    for b in sorted(set(sci["energy_bandpassname"])):
        x = sci[sci["energy_bandpassname"] == b]
        y = Time(np.asarray(x["t_min"], float), format="mjd").decimalyear
        print(" ", b, len(x), "years", collections.Counter(np.round(y, 1)))
