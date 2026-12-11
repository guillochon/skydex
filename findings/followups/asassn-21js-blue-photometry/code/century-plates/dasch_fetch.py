"""Fetch DASCH light curves of ASASSN-21js and matched comparison stars (APASS refcat).

Comparison stars: APASS refcat stars within 20' of the target, B within 0.6 mag and B-V within 0.5 mag
of the target, more than 200 DASCH matches, and no APASS star within 40" brighter than their own
B + 1.5 mag; the 12 nearest are kept. Writes dasch_lc/stars.csv and dasch_lc/lc_<row>.ecsv (the raw
DASCH light curves, about 1 MB each, not committed) next to this script; the daschlab session cache
goes to dasch_sess/ (not committed).

Run: uv run --no-project -q --with daschlab,psutil python dasch_fetch.py   (about 15 minutes)
"""
import sys
import numpy as np
import daschlab
import astropy.units as u
from astropy.coordinates import SkyCoord
from pathlib import Path

try:
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass

HERE = Path(__file__).resolve().parent
OUT = HERE / "dasch_lc"
OUT.mkdir(exist_ok=True)
T = SkyCoord(176.7989733, -62.1768903, unit="deg")
sess = daschlab.open_session(str(HERE / "dasch_sess"))
sess.select_target(coords=T)
sess.select_refcat("apass")
rc = sess.refcat()
pos = rc["pos"]
sep = pos.separation(T).arcmin
mag = np.asarray(rc["stdmag"].filled(np.nan), float)
col = np.asarray(rc["color"].filled(np.nan), float)
nm = np.asarray(rc["num_matches"], int)
it = 0
print("target row", rc[it]["ref_text"], "sep", sep[it] * 60, "arcsec", mag[it], col[it], nm[it])

# isolation: no APASS source with a magnitude within 40" brighter than (own mag + 1.5).
idx1, idx2, d2d, _ = pos.search_around_sky(pos[sep < 20], 40 * u.arcsec)
sub = np.where(sep < 20)[0]
iso = np.ones(len(sub), bool)
for a, b in zip(idx1, idx2):
    ia = sub[a]
    if ia == b:
        continue
    if np.isfinite(mag[b]) and mag[b] < mag[ia] + 1.5:
        iso[a] = False
cand = [k for j, k in enumerate(sub) if iso[j] and k != it and np.isfinite(mag[k])
        and abs(mag[k] - mag[it]) < 0.6 and np.isfinite(col[k]) and abs(col[k] - col[it]) < 0.5
        and nm[k] > 200]
cand = sorted(cand, key=lambda k: sep[k])[:12]
print("target isolated:", "yes" if iso[list(sub).index(it)] else "no")
for k in cand:
    print(f"comp {k} {rc[k]['ref_text']} sep {sep[k]:.1f}' B {mag[k]:.2f} B-V {col[k]:.2f} n {nm[k]}")

rows = [it] + cand
with open(OUT / "stars.csv", "w") as f:
    f.write("row,ref_text,ra,dec,sep_arcmin,apass_B,apass_BV,num_matches,role\n")
    for k in rows:
        f.write(f"{k},{rc[k]['ref_text']},{pos[k].ra.deg:.6f},{pos[k].dec.deg:.6f},{sep[k]:.3f},"
                f"{mag[k]:.3f},{col[k]:.3f},{nm[k]},{'target' if k == it else 'comparison'}\n")
for k in rows:
    fn = OUT / f"lc_{k}.ecsv"
    if fn.exists():
        continue
    lc = sess.lightcurve(int(k))
    if k == it:
        print(lc.colnames)
    lc.write(fn, overwrite=True)
    print("wrote", fn, len(lc))
