"""CATCH (PDS Small Bodies Node) fixed-target search at HSC 44261340: survey images whose footprint contains the
star, all sources. https://catch-api.astro.umd.edu/fixed. Writes a per-survey summary, catch_fixed_summary.json."""
import requests, json, collections
from pathlib import Path
HERE = Path(__file__).resolve().parent
r = requests.get("https://catch-api.astro.umd.edu/fixed", params=dict(ra="11:18:12.896", dec="-32:49:41.83", radius=0, intersection_type="ImageContainsArea"), timeout=600)
print(r.status_code); d = r.json()

rows = d.get("data", d) if isinstance(d, dict) else d
print({k: v for k, v in d.items() if k != "data"} if isinstance(d, dict) else "")
by = collections.defaultdict(list)
for x in rows: by[x["source"]].append(x)
for s, xs in sorted(by.items()):
    dates = sorted(x["date"] for x in xs)
    inwin = [x for x in xs if "2004-05-26" <= x["date"][:10] <= "2013-01-01"]
    print(s, len(xs), dates[0][:10], dates[-1][:10], "in window:", len(inwin), "filters:", sorted({x.get("filter") for x in xs}))
if rows: print(json.dumps(rows[0], indent=1)[:1200])

summ = {s: dict(n=len(xs), first=min(x["date"] for x in xs), last=max(x["date"] for x in xs),
               in_window=sum("2004-05-26" <= x["date"][:10] <= "2013-01-01" for x in xs)) for s, xs in sorted(by.items())}
summ["loneos_products"] = [x["product_id"] for x in by.get("loneos", [])]
(HERE / "catch_fixed_summary.json").write_text(json.dumps(dict(query=d["query"], sources=summ), indent=1))
