"""Download GALEX NGA_NGC3621 coadd + per-visit images and AIS_455 sg75 images from MAST."""
import os, re, psutil
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from astropy.table import Table
from astroquery.mast import Observations
p = Table.read("products.csv")
pat = re.compile(r"^(NGA_NGC3621(_00\d\d)?|AIS_455_sg75|AIS_455_0001_sg75)-[fn]d-(int|skybg|rrhr|cnt)\.fits\.gz$")
pat2 = re.compile(r"^(NGA_NGC3621(_00\d\d)?|AIS_455_sg75|AIS_455_0001_sg75)-(xd-mcat\.fits\.gz|scst\.fits\.gz|visit_qatool_report\.txt|sumstats\.txt|qa\.txt|summary\.txt)$")
done = set()
for r in p:
    f = r["productFilename"]
    if f in done or not (pat.match(f) or pat2.match(f)): continue
    done.add(f)
    out = os.path.join("data", f)
    if os.path.exists(out): continue
    st = Observations.download_file(r["dataURI"], local_path=out)
    print(f, st, flush=True)
print("DONE", len(done))
