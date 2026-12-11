"""Count SSOIS 'orbel' search results (ssois_oe.py output) by year and instrument, and their exposure times.
    python ssois_summary.py OUT.json ssois_oe_*.tsv"""
import csv, json, sys
from collections import Counter, defaultdict
cnt, exp = Counter(), defaultdict(list)
for f in sys.argv[2:]:
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        try:
            mjd = float(r["MJD"])
        except (KeyError, ValueError, TypeError):
            continue
        y = int((mjd - 51544.5) / 365.25 + 2000)
        k = f"{y} {r['Telescope/Instrument']}"
        cnt[k] += 1; exp[k].append(float(r["Exptime"] or 0))
out = {k: dict(n=cnt[k], exptime_max_s=max(exp[k])) for k in sorted(cnt)}
json.dump(out, open(sys.argv[1], "w"), indent=1); print(json.dumps(out, indent=1))
