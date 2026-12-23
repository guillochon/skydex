"""CADC SSOIS search in 3-year windows with osculating heliocentric elements.   python ssois_search.py refit.json ssois.tsv"""
import json, sys, requests, concurrent.futures as cf
import numpy as np
from astropy.time import Time
import nbody as NB, orbit as O
URL = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"
s = np.array(json.load(open(sys.argv[1]))["state"])
def q(y):
    mid = Time(f"{y+1}-07-01T00:00:00", scale="tt")
    p, v, _ = NB.propagate(s, O.EPOCH, [mid.tdb.jd])
    el = NB.helio_elements(np.r_[p[0, 0], v[0, 0]], mid.tdb.jd)["helio"]
    pr = dict(lang="en", search="orbel", epoch=mid.isot[:10], a=f"{el['a']:.7f}", e=f"{el['e']:.7f}", i=f"{el['i']:.7f}", longi=f"{el['node']:.7f}", peri=f"{el['peri']:.7f}", anom=f"{el['M']:.7f}",
              epoch1=f"{y} 01 01", epoch2=f"{y+3} 01 01", eellipse="", eunits="arcseconds", extres="yes", xyres="yes", format="tsv")
    return y, requests.get(URL, params=pr, timeout=280, headers={"User-Agent": "precovery-script"}).text.strip().split("\n")
Y = list(range(1994, 2027, 3)); out = []
with cf.ThreadPoolExecutor(4) as ex:
    for y, L in ex.map(q, Y):
        print(y, len(L) - 1, L[0][:90] if len(L) < 3 else "", flush=True)
        if L[0].startswith("Image"): out += L if not out else L[1:]
open(sys.argv[2], "w", encoding="utf-8").write("\n".join(out) + "\n")
