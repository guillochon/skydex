"""SSOIS search by orbital elements (heliocentric osculating, nominal N-body orbit at each epoch) over windows.
    python ssois_oe.py ELEMENTS.json OUT_PREFIX
"""
import json, sys, requests, time
el = json.load(open(sys.argv[1]))
url = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"
wins = {"2010-07-01": ("1990 01 01", "2012 01 01"), "2013-07-01": ("2012 01 01", "2015 01 01"),
        "2016-07-01": ("2015 01 01", "2018 01 01"), "2019-07-01": ("2018 01 01", "2021 01 01"),
        "2022-07-01": ("2021 01 01", "2024 01 01"), "2025-07-01": ("2024 01 01", "2026 12 10")}
for ep, (e1, e2) in wins.items():
    k = [x for x in el if x.startswith(ep[:4])][0]
    o = el[k]
    p = dict(lang="en", search="orbel", epoch=k, a=f"{o['a']:.6f}", e=f"{o['e']:.7f}", i=f"{o['i']:.6f}",
             longi=f"{o['node']:.6f}", peri=f"{o['peri']:.6f}", anom=f"{o['M']:.7f}", epoch1=e1, epoch2=e2,
             eellipse="20", eunits="arcseconds", extres="yes", xyres="no", format="tsv")
    r = requests.get(url, params=p, timeout=1200)
    open(f"{sys.argv[2]}_{ep[:4]}.tsv", "w", encoding="utf-8").write(r.text)
    n = r.text.count("\n")
    print(ep, e1, e2, r.status_code, n, r.text[:200].replace("\n", " | "))
    time.sleep(2)
