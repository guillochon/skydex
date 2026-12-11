"""SSOIS search by orbital elements (heliocentric osculating, from fit_all.json) -> TSV.  python ssois_orbel.py FIT OUT E1 E2"""
import sys, json, requests
F = json.load(open(sys.argv[1]))
h = F["elements_helio"]
p = dict(lang="en", search="orbel", epoch="2024-12-26.79034", a=f"{h['a']:.6f}", e=f"{h['e']:.7f}", i=f"{h['i']:.6f}",
         longi=f"{h['Omega']:.6f}", peri=f"{h['omega']:.6f}", anom=f"{h['M']:.6f}", epoch1=sys.argv[3], epoch2=sys.argv[4],
         eellipse="", eunits="arcseconds", extres="yes", xyres="yes", format="tsv")
r = requests.get("https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl", params=p, timeout=1800)
open(sys.argv[2], "w", encoding="utf-8").write(r.text)
print(r.status_code, len(r.text.splitlines()))
