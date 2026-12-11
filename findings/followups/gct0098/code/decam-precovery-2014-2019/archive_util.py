"""Small clients for the public archive services used here (anonymous access only; nothing is uploaded but queries).

- Data Lab Query Manager (SQL on NSC DR2, Gaia DR3, Legacy Surveys DR10): sync queries, CSV out. Data Lab's TAP
  service returned JDBC pool errors for every query on 2026-12-10, so the Query Manager endpoint is used instead.
- NOIRLab Astro Data Archive: advanced search (POST JSON) and per-file FITS header service.
"""
import csv
import io
import json
import time
import urllib.error
import urllib.parse
import urllib.request

UA = {"User-Agent": "gct0098-precovery-script"}
DL_QUERY = "https://datalab.noirlab.edu/query/query"
DL_ANON = "anonymous.0.0.anon_access"
ADV = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=50000"
HEADER = "https://astroarchive.noirlab.edu/api/header/{md5}/?format=json"
RETRIEVE = "https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus=0,{k}"


def _open(req, timeout):
    with urllib.request.urlopen(req, timeout=timeout) as f:
        return f.read()


def get(url, timeout=900, tries=5, headers=None):
    err = None
    for k in range(tries):
        try:
            return _open(urllib.request.Request(url, headers={**UA, **(headers or {})}), timeout)
        except urllib.error.HTTPError as e:
            if e.code in (401, 403, 404):
                raise
            err = e
        except (urllib.error.URLError, OSError) as e:
            err = e
        time.sleep(20 * (k + 1))
    raise err


def post_json(url, body, timeout=900):
    req = urllib.request.Request(url, data=json.dumps(body).encode(), headers={**UA, "Content-Type": "application/json"})
    return json.loads(_open(req, timeout))


def datalab_sql(sql, tries=5):
    """Rows (list of dicts, strings) of a PostgreSQL query (q3c functions available) on Data Lab, anonymous."""
    q = urllib.parse.urlencode({"sql": sql, "ofmt": "csv", "out": "", "async": "False"})
    last = None
    for k in range(tries):
        try:
            body = get(f"{DL_QUERY}?{q}", headers={"X-DL-AuthToken": DL_ANON, "X-DL-TimeoutRequest": "600"}, tries=1).decode()
            if body.lstrip().startswith(("Error", "<")):
                raise RuntimeError(body[:300])
            return list(csv.DictReader(io.StringIO(body)))
        except Exception as e:  # noqa: BLE001  (busy server: retry with back-off)
            last = e
            time.sleep(30 * (k + 1))
    raise RuntimeError(f"Data Lab query failed: {last}")


def nsc_cone(ra, dec, radius_deg):
    """NSC DR2 measurements of the objects within a cone (exposure-level rows)."""
    return datalab_sql("SELECT m.measid, m.objectid, m.exposure, m.mjd, m.ra, m.dec, m.raerr, m.decerr, m.filter, m.mag_auto, "
                       "m.magerr_auto, m.flags FROM nsc_dr2.object AS o JOIN nsc_dr2.meas AS m ON m.objectid = o.id "
                       f"WHERE q3c_radial_query(o.ra, o.dec, {ra:.6f}, {dec:.6f}, {radius_deg:.6f})")
