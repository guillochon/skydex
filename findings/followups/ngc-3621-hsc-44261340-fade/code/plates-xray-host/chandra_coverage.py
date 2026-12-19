"""Is HSC 44261340 on exposed ACIS pixels in each Chandra observation? Reports subarray settings, the CCD and
the predicted chip coordinates of the target (from a linear fit of chipx/chipy to sky x/y for events within 60"),
and how many events fall within 15". Run: uv run --no-project -q --with astropy,numpy python chandra_coverage.py"""
import glob, json
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
out = []
for fn in sorted(glob.glob(str(HERE / "chandra" / "*evt2*"))):
    h = fits.open(fn); hd = h["EVENTS"].header; ev = h["EVENTS"].data
    names = [hd[f"TTYPE{i}"].lower() for i in range(1, hd["TFIELDS"] + 1)]
    ix, iy = names.index("x") + 1, names.index("y") + 1
    cen = SkyCoord(hd[f"TCRVL{ix}"], hd[f"TCRVL{iy}"], unit="deg")
    lon, lat = cen.spherical_offsets_to(T)
    tx = hd[f"TCRPX{ix}"] + lon.deg / hd[f"TCDLT{ix}"]; ty = hd[f"TCRPX{iy}"] + lat.deg / hd[f"TCDLT{iy}"]
    r = np.hypot(ev["x"] - tx, ev["y"] - ty) * 0.492
    rec = dict(file=Path(fn).name, subarray=str(hd.get("SUBARRAY")), firstrow=hd.get("FIRSTROW"), nrows=hd.get("NROWS"),
               n_within_15=int((r < 15).sum()), n_within_60=int((r < 60).sum()))
    best = None
    for ccd in sorted(set(int(c) for c in ev["ccd_id"][r < 60])):
        n = (r < 60) & (ev["ccd_id"] == ccd)
        if n.sum() < 30:
            continue
        A = np.c_[ev["x"][n] - tx, ev["y"][n] - ty, np.ones(n.sum())]
        cx = np.linalg.lstsq(A, ev["chipx"][n].astype(float), rcond=None)[0][2]
        cy = np.linalg.lstsq(A, ev["chipy"][n].astype(float), rcond=None)[0][2]
        lo = hd.get("FIRSTROW") or 1
        hi = lo + (hd.get("NROWS") or 1024) - 1
        on = 1 <= cx <= 1024 and lo <= cy <= hi
        rec[f"ccd{ccd}"] = dict(chipx=round(float(cx), 1), chipy=round(float(cy), 1), rows=[lo, hi], on_exposed_area=bool(on),
                                observed_chipy_range=[int(ev["chipy"][n].min()), int(ev["chipy"][n].max())])
    print(rec)
    out.append(rec)
(HERE / "chandra_coverage.json").write_text(json.dumps(out, indent=1))
