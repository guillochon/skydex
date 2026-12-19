"""Download Swift/UVOT sky images + exposure maps for NGC 3621 (obsids 00045607001-011, 00088212001-002)."""
import os, psutil
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from astroquery.mast import Observations
from astropy.coordinates import SkyCoord
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__))
T = SkyCoord(169.553735, -32.828286, unit="deg")
o = Observations.query_criteria(coordinates=T, radius=0.05 * u.deg, obs_collection="SWIFT")
o = o[[str(i).startswith(("00045607", "00088212")) for i in o["obs_id"]]]
p = Observations.get_product_list(o)
names = sorted(set(p["productFilename"]))
print(len(names)); print([n for n in names][:80])
keep = [r for r in p if str(r["productFilename"]).endswith(("_sk.img.gz", "_ex.img.gz")) and "uvot" in str(r["dataURI"]).lower() or str(r["productFilename"]).endswith(("_sk.img.gz", "_ex.img.gz"))]
done = set()
for r in keep:
    f = str(r["productFilename"])
    if f in done or not any(k in f for k in ("uw2", "um2", "uw1")): continue
    done.add(f)
    out = os.path.join(HERE, "data", f)
    if not os.path.exists(out):
        print(f, Observations.download_file(r["dataURI"], local_path=out), flush=True)
print("DONE", len(done))
