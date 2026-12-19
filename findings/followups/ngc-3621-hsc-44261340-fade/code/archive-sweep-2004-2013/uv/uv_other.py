"""Non-GALEX UV epochs at the position (incidental): footprint containment test."""
import numpy as np
from astroquery.mast import Observations
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from matplotlib.path import Path
T = SkyCoord(169.553735, -32.828286, unit="deg")
o = Observations.query_region(T, radius=0.05 * u.deg)
def contains(sreg):
    """True if T inside any POLYGON/CIRCLE of an STC-S region (multi-polygon aware)."""
    s = str(sreg).upper().replace("ICRS", "").replace("FK5", "")
    import re
    parts = re.split(r"(POLYGON|CIRCLE)", s)
    hit, seen = False, False
    for kind, body in zip(parts[1::2], parts[2::2]):
        nums = [float(t) for t in body.split() if re.match(r"^-?[0-9.]+$", t)]
        if kind == "CIRCLE" and len(nums) >= 3:
            seen = True
            hit |= SkyCoord(nums[0], nums[1], unit="deg").separation(T).deg <= nums[2]
        elif kind == "POLYGON" and len(nums) >= 6:
            seen = True
            hit |= bool(Path(np.array(nums[: len(nums)//2*2]).reshape(-1, 2)).contains_point((T.ra.deg, T.dec.deg)))
    return hit if seen else None
rows = []
for r in o:
    wr = str(r["wavelength_region"]).upper()
    if "UV" not in wr: continue
    t = Time(r["t_min"], format="mjd")
    rows.append((t.decimalyear, t.iso[:10], str(r["obs_collection"]), str(r["instrument_name"]), str(r["filters"]),
                 float(r["t_exptime"]), str(r["obs_id"]), str(r["proposal_id"]), contains(r["s_region"])))
for x in sorted(rows):
    if x[2] in ("HST", "SWIFT", "HLSP", "GALEX"):
        print(f"{x[0]:.3f} {x[1]} {x[2]:6s} {x[3]:16s} {x[4]:10s} {x[5]:8.0f} {x[6]:45s} prop={x[7]} contains={x[8]} {'IN-WINDOW' if 2004.4<=x[0]<=2013.0 else ''}")
