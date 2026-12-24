"""Download the public data into raw/. ASAS-SN needs a free Sky Patrol V3 token in the variable ASASSNV3_TOKEN."""
import io, json, os
from pathlib import Path
import pandas as pd, requests
R = Path("raw"); (R / "nb").mkdir(parents=True, exist_ok=True)
ra, de = 103.555981, -10.760630
get = lambda n, u, **k: (R / n).write_bytes(requests.get(u, timeout=90, **k).content)
get("pm.asas", "https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?065413-1045.6,asas3")
get("ps1_det.csv", "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv", params=dict(ra=ra, dec=de, radius=0.0008, pagesize=5000))
get("skym.csv", "https://skymapper.anu.edu.au/sm-cone/public/query", params=dict(CATALOG="dr4.photometry", RA=ra, DEC=de, SR=0.0008, VERB=3, RESPONSEFORMAT="CSV"))
b = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"
def lc(cat, ref, gsc, out):
    (R / out).write_bytes(requests.post(b + "lightcurve", json=dict(refcat=cat, ref_number=int(ref), gsc_bin_index=int(gsc)), timeout=90).content)
def cat(c, r):
    q = requests.post(b + "querycat", json=dict(refcat=c, ra_deg=ra, dec_deg=de, radius_arcsec=r), timeout=90).json()
    return pd.read_csv(io.StringIO("\n".join(q)))
for c, ref in (("apass", 406541342104538), ("atlas", 9622699387)):
    d = cat(c, 20); d = d[d.ref_number == ref].iloc[0]; lc(c, ref, d.gsc_bin_index, f"dasch_{c}_{ref}.json")
d = cat("apass", 900)
d = d[d.stdmag.between(14.4, 15.4) & (d.num_matches > 200) & (d.dra_asec.abs() + d.ddec_asec.abs() > 30)]
for _, x in d.iloc[(d.dra_asec**2 + d.ddec_asec**2).argsort()][:24].iterrows():
    lc("apass", x.ref_number, x.gsc_bin_index, f"nb/{int(x.ref_number)}.json")
from asassnV3 import Client
Client().star_lc(46341494).save("raw/pm_aperture.csv", diagnostics=False)
