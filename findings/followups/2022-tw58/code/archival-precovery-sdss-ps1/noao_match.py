"""Which NOIRLab archive exposures (1990-2022) contain the predicted position?"""
import json, math, sys
import numpy as np
from astropy.time import Time
import orbitlib as O

HALF = dict(decam=1.1, mosaic_1=0.3, mosaic_1_1=0.3, mosaic_2=0.3, mosaic3=0.3, soi=0.04, y4kcam=0.17, goodman=0.06,
            ccd_imager=0.12, andicam=0.05, osiris=0.05, newfirm=0.24, ispi=0.09, whirc=0.03, flamingos=0.05,
            spartan=0.04, cpapir=0.25, sami=0.03, hlsp_mosaic=0.5, hlsp_decam=0.2, ir_imager=0.05)
fitfile = sys.argv[1]
import os, requests
if not os.path.exists("noao.json"):   # NOIRLab Astro Data Archive: every object image in the box, 1990 - 2022-09
    q = {"outfields": ["md5sum", "archive_filename", "instrument", "telescope", "proc_type", "prod_type", "obs_type", "caldat",
                       "ra_center", "dec_center", "exposure", "ifilter", "dateobs_center", "dateobs_min"],
         "search": [["ra_center", 104, 126], ["dec_center", -19.5, -6], ["obs_type", "object"], ["prod_type", "image"],
                    ["caldat", "1990-01-01", "2022-09-01"]]}
    r = requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?limit=200000&rectype=file", json=q, timeout=600)
    open("noao.json", "w").write(r.text)
d = json.load(open("noao.json"))[1:]
d = [x for x in d if x["instrument"] in HALF and x["dateobs_center"] and x["proc_type"] in ("raw", "instcal", "stacked")]
f = np.load(fitfile)
t = Time([x["dateobs_center"].replace("Z", "").replace(" ", "T")[:23] for x in d], scale="utc")
# geocentric prediction is enough for a footprint test (parallax < 0.1")
jd = np.round(t.jd, 3)
uj, inv = np.unique(jd, return_inverse=True)
tu = Time(uj, format="jd", scale="utc")
uv, _, _ = O.predict(f["state"][None], float(f["t0"]), tu, O.observer_bary(tu, "500"))
ra, dec = O.radec(uv[:, 0])
out = []
for k, x in enumerate(d):
    i = inv[k]
    e, n = O.tangent_offsets(ra[i], dec[i], x["ra_center"], x["dec_center"])
    h = HALF[x["instrument"]] * 3600
    if abs(e) < h and abs(n) < h:
        out.append(dict(x, pred_ra=float(ra[i]), pred_dec=float(dec[i]), off_e=float(e), off_n=float(n)))
out.sort(key=lambda x: x["dateobs_center"])
json.dump(out, open("noao_hits.json", "w"), indent=0)
for x in out:
    print(x["dateobs_center"][:19], x["instrument"], x["proc_type"], x["ifilter"][:12] if x["ifilter"] else "", x["exposure"],
          f"{x['off_e']/3600:+.2f} {x['off_n']/3600:+.2f}", x["archive_filename"].split("/")[-1])
