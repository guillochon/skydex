"""Check MAST for gPhoton-derived HLSPs (GFCAT, GLCAT) or any other UV obs at the position."""
from astroquery.mast import Observations
from astropy.coordinates import SkyCoord
import astropy.units as u
T = SkyCoord(169.553735, -32.828286, unit="deg")
o = Observations.query_region(T, radius=0.05 * u.deg)
import collections
print(collections.Counter([(str(a), str(b)) for a, b in zip(o["obs_collection"], o["wavelength_region"])]))
for r in o:
    if r["obs_collection"] == "HLSP" or "UV" in str(r["wavelength_region"]).upper():
        print(r["obs_collection"], r["provenance_name"], r["instrument_name"], r["filters"], r["target_name"], r["t_min"], r["t_exptime"], r["obs_id"])
