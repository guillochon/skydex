"""Swift coverage summary (from xray_search.json) and supernova/transient catalogue search near HSC 44261340:
VizieR Asiago SN catalogue (B/sn) within 10' and the Open Supernova Catalog API for NGC 3621.
Run: uv run --no-project -q --with astropy,astroquery,requests python sn_swift_check.py"""
import json
from pathlib import Path
import numpy as np, requests
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
x = json.loads((HERE / "xray_search.json").read_text())
sw = [r for r in x["swiftmastr"] if r["dist_arcmin"] < 8]
t = np.array([r["start_time"] for r in sw]); xe = np.array([r["xrt_exposure"] for r in sw])
yrs = np.floor(Time(t, format="mjd").decimalyear).astype(int)
out = {"swift_within_8arcmin": dict(n_obs=len(sw), xrt_ks_total=round(xe.sum() / 1e3, 1),
       by_year={int(y): dict(n=int((yrs == y).sum()), xrt_ks=round(xe[yrs == y].sum() / 1e3, 1)) for y in np.unique(yrs)})}
print(out)
v = Vizier(columns=["**"], row_limit=-1)  # the CDS server returned HTTP 404 on 2026-12-18
for cat in ["B/sn/sncat"]:
    try:
        r = v.query_region(T, radius=10 * u.arcmin, catalog=cat)
        out[cat] = [dict(zip(r[0].colnames, [str(a) for a in row])) for row in r[0]] if len(r) else []
    except Exception as e:
        out[cat] = f"error {e}"
    print(cat, out[cat])
(HERE / "sn_swift_check.json").write_text(json.dumps(out, indent=1, default=str))
