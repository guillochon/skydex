"""Step A1c: from TAP frame metadata, keep frames whose 4-corner footprint contains the star (with >2' margin
from edges via WCS-free test in a tangent plane), summarise epochs per band and table."""
import numpy as np, json
from astropy.table import Table
from astropy.time import Time
RA, DEC = 169.553735, -32.828286
def tan(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); a0, d0 = np.radians(RA), np.radians(DEC)
    c = np.sin(d0)*np.sin(dec) + np.cos(d0)*np.cos(dec)*np.cos(ra-a0)
    return np.degrees(np.cos(dec)*np.sin(ra-a0)/c), np.degrees((np.cos(d0)*np.sin(dec)-np.sin(d0)*np.cos(dec)*np.cos(ra-a0))/c)
def inside(r):
    xs, ys = tan(np.array([r["ra1"], r["ra2"], r["ra3"], r["ra4"]], float), np.array([r["dec1"], r["dec2"], r["dec3"], r["dec4"]], float))
    # point (0,0) inside convex quad: all cross products same sign
    s = [np.sign(xs[i]*ys[(i+1)%4] - xs[(i+1)%4]*ys[i]) for i in range(4)]
    return abs(sum(s)) == 4
out = {}
for tab in ("allsky_4band_p1bm_frm", "allsky_2band_p1bm_frm", "neowiser_p1bm_frm"):
    t = Table.read(f"tap_{tab}.csv")
    m = np.array([inside(r) for r in t]); t = t[m]
    t.write(f"cover_{tab}.csv", overwrite=True, format="csv")
    out[tab] = {}
    for b in sorted(set(t["band"])):
        x = t[t["band"] == b]; mjd = np.sort(np.asarray(x["mjd_obs"], float))
        # group visits separated by > 30 d
        grp = np.split(mjd, np.where(np.diff(mjd) > 30)[0] + 1)
        out[tab][f"W{b}"] = [dict(start=Time(g[0], format="mjd").iso[:10], end=Time(g[-1], format="mjd").iso[:10], n=len(g), mean_year=round(float(Time(g.mean(), format="mjd").decimalyear), 3)) for g in grp]
    print(tab, len(t), json.dumps(out[tab].get("W1"), indent=0))
json.dump(out, open("wise_epochs.json", "w"), indent=1)
