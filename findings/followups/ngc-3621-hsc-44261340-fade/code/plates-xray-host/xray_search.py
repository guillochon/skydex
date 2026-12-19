"""X-ray / UV / supernova catalogue search at HSC 44261340 (NGC 3621) through the HEASARC TAP service:
observation logs (Chandra, XMM, Swift, ROSAT, NuSTAR) and source catalogues (CSC 2.1, 4XMM, 2SXPS/LSXPS,
ROSAT 2RXS, the ULX catalogue; tables missing from the service are reported as not available).
Run: uv run --no-project -q --with astroquery,astropy,pyvo python xray_search.py
"""
import json
from pathlib import Path
import pyvo
HERE = Path(__file__).resolve().parent
RA, DEC = 169.553735, -32.828286
tap = pyvo.dal.TAPService("https://heasarc.gsfc.nasa.gov/xamin/vo/tap")
TABLES = {  # table: radius in arcmin
    "chanmaster": 12, "xmmmaster": 15, "swiftmastr": 12, "numaster": 8, "rosmaster": 30,
    "csc": 0.5, "xmmssc": 0.5, "swiftsxps": 1.0, "lsxps": 1.0, "rass2rxs": 1.0, "erassmain": 1.0,
    "uvotssc": 0.3, "xmmom": 0.2, "ulxngcat": 1.0,
}
out = {}
avail = {r["table_name"] for r in tap.search("SELECT table_name FROM TAP_SCHEMA.tables")}
for t, r in TABLES.items():
    if t not in avail:
        print(t, "not available"); out[t] = "not available"; continue
    q = f"SELECT *, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{RA},{DEC}))*60 AS dist_arcmin FROM {t} " \
        f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},{r/60}))=1 ORDER BY dist_arcmin"
    try:
        tb = tap.search(q).to_table()
    except Exception as e:
        print(t, "error", e); out[t] = f"error {e}"; continue
    print(f"== {t}: {len(tb)} rows within {r}'")
    keep = [c for c in tb.colnames if c in ("name", "obsid", "time", "start_time", "exposure", "detector",
            "instrument", "dist_arcmin", "flux", "flux_aper_b", "flux_ap_b", "ep_8_flux", "sc_ep_8_flux",
            "count_rate", "status", "ra", "dec", "error_radius", "pos_err", "xrt_exposure", "uvot_exposure",
            "target_name", "obs_type", "significance", "b_flux_aper", "lc_type")]
    rows = [{c: (str(x) if not isinstance(x, (int, float)) else float(x)) for c, x in zip(keep, row)}
            for row in tb[keep]]
    out[t] = rows
    for row in rows[:12]:
        print("  ", row)
(HERE / "xray_search.json").write_text(json.dumps(out, indent=1, default=str))
