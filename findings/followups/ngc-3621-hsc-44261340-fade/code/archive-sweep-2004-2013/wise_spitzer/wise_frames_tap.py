"""Step A1b: WISE single-exposure frame metadata (TAP) whose footprint contains HSC 44261340.
Frame tables: allsky_4band_p1bm_frm, allsky_3band_p1bm_frm, allsky_2band_p1bm_frm, neowiser_p1bm_frm.
Select frames with centre within 0.8 deg, then test the 47' footprint with WCS (pixel-level)."""
import pyvo, numpy as np, json
from astropy.time import Time
RA, DEC = 169.553735, -32.828286
i = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
res = {}
for tab in ("allsky_4band_p1bm_frm", "allsky_3band_p1bm_frm", "allsky_2band_p1bm_frm", "neowiser_p1bm_frm"):
    try:
        cols = i.run_sync(f"SELECT TOP 1 * FROM {tab}").to_table().colnames
    except Exception as e:
        print(tab, "ERR", str(e)[:200]); continue
    print(tab, cols[:60])
    q = f"SELECT * FROM {tab} WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},0.75))=1"
    t = i.run_sync(q, maxrec=100000).to_table()
    print(tab, "frames within 0.75deg:", len(t))
    t.write(f"tap_{tab}.csv", overwrite=True, format="csv")
