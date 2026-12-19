"""Run: uv run --no-project -q --with astroquery,astropy python host_sfr.py
NGC 3621 SFR and stellar mass from z0MGS (Leroy et al. 2019, VizieR J/ApJS/244/24) and the PHANGS-ALMA sample table
(Leroy et al. 2021, J/ApJS/257/43)."""
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord
import astropy.units as u
v = Vizier(columns=["**"], row_limit=-1); v.VIZIER_SERVER = "vizier.cfa.harvard.edu"
c = SkyCoord(169.5687958, -32.8138147, unit="deg")
for cat in ["J/ApJS/244/24", "J/ApJS/257/43"]:
    try:
        r = v.query_region(c, radius=1*u.arcmin, catalog=cat)
        for t in r:
            print("==", t.meta.get("name"), t.meta.get("description"))
            for row in t:
                print({k: row[k] for k in t.colnames})
    except Exception as e:
        print(cat, "error", e)
