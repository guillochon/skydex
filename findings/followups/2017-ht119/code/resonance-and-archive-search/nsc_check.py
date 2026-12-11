"""Catalog cross-check: NOIRLab Source Catalog DR2 measurements within 3" of the predicted position at each DECam
exposure epoch, through the NOIRLab Astro Data Lab query manager (anonymous access, synchronous SQL).
A measurement at the exposure's own time whose object has ndet = 1 is a mover candidate; ndet > 2 is a static source.

    python nsc_check.py <decam_meas.json> <out.json>
"""
import csv, io, json, math, sys, time
import requests
from astropy.time import Time

QM = "https://datalab.noirlab.edu/query/query"
HDR = {"X-DL-AuthToken": "anonymous.0.0.anon_access", "User-Agent": "skydex-precovery"}


def query(sql, tries=4):
    for k in range(tries):
        try:
            r = requests.get(QM, params=dict(sql=sql, ofmt="csv", out="", **{"async": "False"}), headers=HDR,
                             timeout=900)
            if r.status_code == 200 and not r.text.lstrip().startswith(("Error", "<")):
                return list(csv.DictReader(io.StringIO(r.text)))
            err = f"HTTP {r.status_code}: {r.text[:200]}"
        except requests.RequestException as e:
            err = str(e)
        time.sleep(30 * (k + 1))
    raise RuntimeError(err)


def main():
    meas = json.load(open(sys.argv[1]))
    out = []
    for m in meas:
        sql = ("SELECT m.measid, m.objectid, m.mjd, m.ra, m.dec, m.filter, m.mag_auto, m.magerr_auto, o.ndet "
               "FROM nsc_dr2.object AS o JOIN nsc_dr2.meas AS m ON m.objectid = o.id "
               f"WHERE q3c_radial_query(o.ra, o.dec, {m['pred_ra']:.6f}, {m['pred_dec']:.6f}, {3 / 3600:.6f})")
        try:
            rows = query(sql)
        except Exception as e:      # noqa: BLE001
            out.append(dict(utc=m["utc_mid"], error=str(e)[:200]))
            print(m["utc_mid"], "error", str(e)[:120], flush=True)
            continue
        t = Time(m["utc_mid"]).mjd
        hits = []
        for r in rows:
            if abs(float(r["mjd"]) - t) >= 0.01:
                continue
            d = math.hypot((float(r["ra"]) - m["pred_ra"]) * math.cos(math.radians(m["pred_dec"])),
                           float(r["dec"]) - m["pred_dec"]) * 3600
            hits.append(dict(measid=r["measid"], sep_arcsec=d, mag=r["mag_auto"], band=r["filter"], ndet=r["ndet"]))
        out.append(dict(utc=m["utc_mid"], band=m["band"], n_rows_cone=len(rows), hits=hits))
        print(m["utc_mid"], m["band"], len(rows), hits, flush=True)
    json.dump(out, open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
