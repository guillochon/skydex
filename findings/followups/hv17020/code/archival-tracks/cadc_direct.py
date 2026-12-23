"""CFHT MegaPrime and Subaru frames after 2020 straight from CADC's CAOM tables (SSOIS can lag), matched to the prediction.
    python cadc_direct.py refit.json cadc_direct.csv"""
import csv, io, json, sys, requests
import numpy as np
from astropy.time import Time
import track as T
fit = json.load(open(sys.argv[1]))
q = """SELECT o.collection, o.instrument_name, o.observationID, o.target_name, o.proposal_id, p.productID, p.calibrationLevel, p.energy_bandpassName, p.time_bounds_lower, p.time_exposure, p.dataRelease,
COORD1(CENTROID(p.position_bounds)) AS ra, COORD2(CENTROID(p.position_bounds)) AS dec FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID=p.obsID
WHERE o.collection IN ('CFHT','CFHTMEGAPIPE','SUBARU','SUBARUCADC') AND INTERSECTS(CIRCLE('ICRS',7.0,2.0,4.5), p.position_bounds)=1 AND p.time_bounds_lower > 58900 AND p.dataProductType='image'"""
r = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync", params=dict(LANG="ADQL", REQUEST="doQuery", RESPONSEFORMAT="csv", QUERY=q), timeout=110, headers={"User-Agent": "precovery-script"})
R = list(csv.DictReader(io.StringIO(r.text))); print(len(R), "planes", r.text[:300] if len(R) < 2 else "")
t = Time([float(x["time_bounds_lower"]) for x in R], format="mjd", scale="utc"); e = T.ephem(fit, t, "T14"); out = []
for k, x in enumerate(R):
    dx = (float(x["ra"]) - e[0][k]) * np.cos(np.radians(e[1][k])); dy = float(x["dec"]) - e[1][k]
    x.update(utc=t[k].isot[:19], pred_ra=round(float(e[0][k]), 5), pred_dec=round(float(e[1][k]), 5), dx_deg=round(dx, 3), dy_deg=round(dy, 3), inside=abs(dx) < 0.55 and abs(dy) < 0.55); out.append(x)
out.sort(key=lambda x: x["utc"])
if out:
    w = csv.DictWriter(open(sys.argv[2], "w", newline=""), list(out[0])); w.writeheader(); w.writerows(out)
import collections
c = collections.Counter((x["utc"][:10], x["instrument_name"], x["energy_bandpassName"], x["time_exposure"][:5], x["target_name"], x["inside"], x["dataRelease"][:10]) for x in out if abs(x["dx_deg"]) < 1.2 and abs(x["dy_deg"]) < 1.2)
for k, v in sorted(c.items(), key=str): print(v, *k)
