"""Which ESO raw science frames (to 2022-08) contain the predicted position?"""
import csv, json, sys
import numpy as np
from astropy.time import Time
import orbitlib as O

HALF = dict(OMEGACAM=0.5, WFI=0.27, FORS1=0.06, FORS2=0.06, VIMOS=0.13, EFOSC=0.035, EMMI=0.08, SUSI2=0.04, GROND=0.04,
            VIRCAM=0.75, WFCAM=0.45, HAWKI=0.06, SOFI=0.04, ISAAC=0.04, MUSE=0.017)
f = np.load(sys.argv[1])
import os, requests
if not os.path.exists("eso_raw.csv"):   # ESO archive raw science frames in the box, before 2022-09
    q = ("SELECT instrument, ra, dec, mjd_obs, exposure, filter_path, dp_type, dp_id FROM dbo.raw WHERE ra BETWEEN 104 AND 126 "
         "AND dec BETWEEN -19.5 AND -6 AND dp_cat='SCIENCE' AND mjd_obs < 59830")
    r = requests.get("https://archive.eso.org/tap_obs/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                                                                          MAXREC=200000, QUERY=q), timeout=900)
    open("eso_raw.csv", "w").write(r.text)
rows = [r for r in csv.DictReader(open("eso_raw.csv")) if r["instrument"].split("/")[0] in HALF and r["dp_type"].startswith("OBJECT")]
mjd = np.array([float(r["mjd_obs"]) + float(r["exposure"] or 0) / 2 / 86400 for r in rows])
uj, inv = np.unique(np.round(mjd, 3), return_inverse=True)
tu = Time(uj, format="mjd", scale="utc")
uv, _, _ = O.predict(f["state"][None], float(f["t0"]), tu, O.observer_bary(tu, "500"))
ra, dec = O.radec(uv[:, 0])
out = []
for k, r in enumerate(rows):
    i = inv[k]
    e, n = O.tangent_offsets(ra[i], dec[i], float(r["ra"]), float(r["dec"]))
    h = HALF[r["instrument"].split("/")[0]] * 3600
    if abs(e) < h and abs(n) < h:
        out.append(dict(r, pred_ra=float(ra[i]), pred_dec=float(dec[i]), off_e=float(e), off_n=float(n),
                        date=tu[i].iso[:19]))
out.sort(key=lambda x: float(x["mjd_obs"]))
json.dump(out, open("eso_hits.json", "w"), indent=0)
for x in out:
    print(x["date"], x["instrument"], x["filter_path"], x["exposure"], f"{x['off_e']/3600:+.2f} {x['off_n']/3600:+.2f}", x["dp_id"])
