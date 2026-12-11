"""SSOIS 'orbel' searches with heliocentric osculating elements (N-body fit) at the middle of each 5-year window.
    python ssois_orbel.py fit.json out.tsv"""
import json, sys, time
import numpy as np, requests
from astropy.time import Time
import nbody as NB
URL = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"
fit = json.load(open(sys.argv[1]))
st = np.array(fit["state"])
out = []
for y0 in (1999, 2004, 2009, 2014, 2019):
    mid = Time(f"{y0+2}-07-01T00:00:00", scale="tt")
    pos, vel, _ = NB.propagate(st, fit["epoch_jd_tdb"], [mid.tdb.jd])
    el = NB.helio_elements(np.r_[pos[0, 0], vel[0, 0]], mid.tdb.jd)["helio"]
    q = dict(lang="en", search="orbel", epoch=mid.isot[:10], a=f"{el['a']:.7f}", e=f"{el['e']:.7f}", i=f"{el['i']:.7f}",
             longi=f"{el['node']:.7f}", peri=f"{el['peri']:.7f}", anom=f"{el['M']:.7f}",
             epoch1=f"{y0} 01 01", epoch2=f"{y0+5} 01 01" if y0 < 2019 else "2020 02 01", eellipse="", eunits="arcseconds",
             extres="yes", xyres="yes", format="tsv")
    r = requests.get(URL, params=q, timeout=900, headers={"User-Agent": "precovery-script"})
    L = r.text.strip().split("\n")
    print(y0, el["a"], len(L) - 1, L[0][:80] if len(L) < 2 else "", flush=True)
    if L[0].startswith("Image"):
        if not out:
            out.append(L[0])
        out += L[1:]
    time.sleep(2)
open(sys.argv[2], "w", encoding="utf-8").write("\n".join(out) + "\n")
