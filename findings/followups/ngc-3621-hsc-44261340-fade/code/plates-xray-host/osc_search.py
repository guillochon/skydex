"""Open Supernova Catalog (github.com/astrocatalogs/supernovae, output/catalog.json) search: every entry
within 10' of HSC 44261340 or with host NGC 3621. Also reports the catalogue's latest discovery date.
Download first: curl -L -o osc/catalog.json https://raw.githubusercontent.com/astrocatalogs/supernovae/master/output/catalog.json
Run: uv run --no-project -q --with astropy python osc_search.py"""
import json
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
cat = json.loads((HERE / "osc" / "catalog.json").read_text(encoding="utf-8"))
hits, ras, decs, idx, latest = [], [], [], [], ""
for i, e in enumerate(cat):
    d = (e.get("discoverdate") or [{}])[0].get("value", "")
    if len(d.split("/")[0]) == 4:
        latest = max(latest, d)
    host = " ".join(h.get("value", "") for h in e.get("host", []))
    if "3621" in host.replace(" ", ""):
        hits.append(i)
    if e.get("ra") and e.get("dec"):
        ras.append(e["ra"][0]["value"]); decs.append(e["dec"][0]["value"]); idx.append(i)
c = SkyCoord(ras, decs, unit=(u.hourangle, u.deg))
sep = c.separation(T).arcmin
near = [idx[k] for k in np.where(sep < 10)[0]]
out = []
for i in sorted(set(hits) | set(near)):
    e = cat[i]
    s = SkyCoord(e["ra"][0]["value"], e["dec"][0]["value"], unit=(u.hourangle, u.deg)).separation(T).arcsec if e.get("ra") else None
    rec = dict(name=e["name"], discoverdate=(e.get("discoverdate") or [{}])[0].get("value"),
               type=[x["value"] for x in e.get("claimedtype", [])], host=[x["value"] for x in e.get("host", [])],
               ra=e.get("ra", [{}])[0].get("value"), dec=e.get("dec", [{}])[0].get("value"),
               sep_arcsec=round(s, 1) if s is not None else None)
    out.append(rec); print(rec)
print("entries", len(cat), "latest discovery date in file", latest)
(HERE / "osc_search.json").write_text(json.dumps(dict(n_entries=len(cat), latest_discoverdate=latest, matches=out), indent=1))
