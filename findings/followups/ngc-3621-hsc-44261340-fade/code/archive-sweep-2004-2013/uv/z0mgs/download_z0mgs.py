"""Download z0MGS (Leroy+2019) PGC34554 = NGC 3621 GALEX FUV/NUV and WISE W1-W2 (7.5") maps from IRSA."""
import os, requests
HERE = os.path.dirname(os.path.abspath(__file__))
B = "https://irsa.ipac.caltech.edu/data/WISE/z0MGS/images/PGC34554/"
for f in ["fuv_gauss7p5", "fuv_gauss7p5_weight", "fuv_gauss7p5_stars", "nuv_gauss7p5", "nuv_gauss7p5_weight",
          "nuv_gauss7p5_stars", "w1_gauss7p5", "w2_gauss7p5", "w3_gauss7p5", "fuv_gauss15", "nuv_gauss15"]:
    fn = f"PGC34554_{f}.fits"; p = os.path.join(HERE, "data", fn)
    if os.path.exists(p): continue
    r = requests.get(B + fn, timeout=300); print(fn, r.status_code, len(r.content))
    if r.status_code == 200: open(p, "wb").write(r.content)
