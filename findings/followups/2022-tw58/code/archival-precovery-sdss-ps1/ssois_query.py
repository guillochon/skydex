"""CADC SSOIS: every archive image that holds 2022 TW58 (MPC orbit from CADC's MPCORB copy) between 1990-01-01
and 2026-12-01, within 60" of the predicted place. -> ssois_images.csv, and a per-telescope/year count."""
import collections, csv, html, re
import requests

URL = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"
p = dict(lang="en", object="2022 TW58", search="bynameCADC", epoch1="1990-01-01", epoch2="2026-12-01",
         eellipse="60", eunits="arcseconds", extres="no", xyres="no")
s = requests.get(URL, params=p, timeout=900).text
rows = []
for r in re.findall(r'<tr class="small">(.*?)</tr>', s, re.S):
    td = [html.unescape(re.sub("<[^>]*>", "", t)).strip() for t in re.findall(r"<td>(.*?)</td>", r, re.S)]
    rows.append(dict(image=td[0], utc=td[1], filter=td[2], exptime=td[3], ra=td[4], dec=td[5], telescope=td[7]))
with open("ssois_images.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
c = collections.Counter((r["telescope"], r["utc"][:4]) for r in rows)
for k in sorted(c):
    print(f"{k[0]:20s} {k[1]} {c[k]}")
