from astroquery.mast import Observations
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.time import Time
T = SkyCoord(169.553735, -32.828286, unit="deg")
o = Observations.query_criteria(coordinates=T, radius=0.7*u.deg, obs_collection="GALEX")
o.write("observations.csv", overwrite=True)
for r in o:
    print(r["obsid"], r["obs_id"], r["target_name"], r["filters"], r["t_exptime"], Time(r["t_min"],format="mjd").iso[:16], Time(r["t_max"],format="mjd").iso[:16], r["project"], round(SkyCoord(r["s_ra"],r["s_dec"],unit="deg").separation(T).deg,3))
