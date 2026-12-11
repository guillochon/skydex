"""Fetch the MegaCam CCD (Elixir-processed 'p' frame) holding ELS25A's predicted place, from CADC (SSOIS links)."""
import csv, sys, time, requests
from pathlib import Path
rows = [r for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t") if "CFHT" in r["Telescope/Instrument"]]
D = Path(sys.argv[2]); D.mkdir(exist_ok=True)
for r in rows:
    f = D / f"{r['Image']}_{r['Ext']}.fits"
    if f.exists():
        continue
    for k in range(3):
        try:
            x = requests.get(r["Datalink"], timeout=900)
            if x.status_code == 200 and x.content[:6] == b"SIMPLE":
                f.write_bytes(x.content); print(f, len(x.content)); break
            print("HTTP", x.status_code, x.text[:200])
        except Exception as e:
            print("retry", e)
        time.sleep(15)
