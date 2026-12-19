"""Queue ATLAS forced photometry (fallingstar-data.com) at HSC 44261340 and at control positions, poll, save CSVs.
Needs an ATLAS forced-photometry API token in the ATLAS_TOKEN environment variable. usage: atlas_submit.py"""
import os, time, json, sys, requests
tok = os.environ["ATLAS_TOKEN"]
H = {"Authorization": f"Token {tok}", "Accept": "application/json"}
BASE = "https://fallingstar-data.com/forcedphot"
RA, DEC = 169.553735, -32.828286
import numpy as np
targets = {"star": (RA, DEC)}
# control positions 10-11" away, outside the star's ATLAS PSF but in the same disk region
for k, (dx, dy) in enumerate([(10, 0), (-10, 0), (0, 10), (0, -10), (8, 8), (-8, -8)]):
    targets[f"ctrl{k}"] = (RA + dx/3600/np.cos(np.radians(DEC)), DEC + dy/3600)
os.makedirs("lc", exist_ok=True)
for name, (ra, dec) in targets.items():
    out = f"lc/{name}.csv"
    if os.path.exists(out): continue
    while True:
        r = requests.post(f"{BASE}/queue/", headers=H, data={"ra": ra, "dec": dec, "mjd_min": 57000, "send_email": False, "use_reduced": False})
        if r.status_code == 201: url = r.json()["url"]; break
        if r.status_code == 429: time.sleep(int(r.json().get("detail", "x 30").split()[-2]) if "seconds" in r.text else 30); continue
        sys.exit(f"{name}: {r.status_code} {r.text[:200]}")
    print(name, "queued", flush=True)
    while True:
        time.sleep(15)
        j = requests.get(url, headers=H).json()
        if j.get("finishtimestamp"):
            if not j.get("result_url"): print(name, "no result:", j.get("error_msg")); break
            txt = requests.get(j["result_url"], headers=H).text
            open(out, "w").write(txt); print(name, "rows", txt.count("\n") - 1, flush=True)
            requests.delete(url, headers=H); break
