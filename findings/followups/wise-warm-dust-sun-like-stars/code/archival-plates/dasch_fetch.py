"""Fetch DASCH light curves of the four stars and of matched comparison stars (APASS refcat).

Adapted from the ASASSN-21js century-plates follow-up (findings/followups/asassn-21js-blue-photometry/
code/century-plates/dasch_fetch.py).

For each star: the nearest APASS refcat row must lie within 3" of the Gaia DR3 position. Comparison
stars: APASS refcat stars within 20' of the star, B within 0.6 mag and B-V within 0.4 mag of the star,
at least half as many DASCH matches as the star, and no APASS star within 40" brighter than their own
B + 1.5 mag; the 8 nearest are kept. Writes dasch_lc/<star>/stars.csv and dasch_lc/<star>/lc_<row>.ecsv
(raw DASCH light curves, not committed); the daschlab session cache goes to dasch_sess/<star>/
(not committed).

Run: uv run --no-project -q --with daschlab,psutil python dasch_fetch.py [star ...]
"""
import sys
from pathlib import Path

import astropy.units as u
import daschlab
import numpy as np
from astropy.coordinates import SkyCoord

from targets import TARGETS

try:
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass

HERE = Path(__file__).resolve().parent
N_COMP = 8


def fetch(name):
    p = TARGETS[name]
    out = HERE / "dasch_lc" / name
    out.mkdir(parents=True, exist_ok=True)
    T = SkyCoord(p["ra"], p["dec"], unit="deg")
    sess = daschlab.open_session(str(HERE / "dasch_sess" / name))
    sess.select_target(coords=T)
    sess.select_refcat("apass")
    rc = sess.refcat()
    pos = rc["pos"]
    sep = pos.separation(T).arcmin
    mag = np.asarray(rc["stdmag"].filled(np.nan), float)
    col = np.asarray(rc["color"].filled(np.nan), float)
    nm = np.asarray(rc["num_matches"], int)
    it = int(np.argmin(sep))
    print(f"{name}: target row {it} {rc[it]['ref_text']} sep {sep[it] * 60:.2f} arcsec B {mag[it]:.2f} "
          f"B-V {col[it]:.2f} matches {nm[it]}")
    if sep[it] * 60 > 3:
        raise SystemExit(f"{name}: nearest refcat row is {sep[it] * 60:.1f} arcsec away")
    bt = mag[it] if np.isfinite(mag[it]) else p["b"]
    ct = col[it] if np.isfinite(col[it]) else p["b"] - p["v"]
    sub = np.where(sep < 20)[0]
    i1, i2, _, _ = pos.search_around_sky(pos[sub], 40 * u.arcsec)
    iso = np.ones(len(sub), bool)
    for a, b in zip(i1, i2):
        if sub[a] != b and np.isfinite(mag[b]) and mag[b] < mag[sub[a]] + 1.5:
            iso[a] = False
    cand = [k for j, k in enumerate(sub) if iso[j] and k != it and np.isfinite(mag[k]) and abs(mag[k] - bt) < 0.6
            and np.isfinite(col[k]) and abs(col[k] - ct) < 0.4 and nm[k] >= 0.5 * nm[it]]
    cand = sorted(cand, key=lambda k: sep[k])[:N_COMP]
    print(f"{name}: target isolated: {'yes' if iso[list(sub).index(it)] else 'no'}; {len(cand)} comparison stars")
    rows = [it] + cand
    with open(out / "stars.csv", "w") as f:
        f.write("row,ref_text,ra,dec,sep_arcmin,apass_B,apass_BV,num_matches,isolated,role\n")
        for k in rows:
            f.write(f"{k},{rc[k]['ref_text']},{pos[k].ra.deg:.6f},{pos[k].dec.deg:.6f},{sep[k]:.3f},"
                    f"{mag[k]:.3f},{col[k]:.3f},{nm[k]},{int(iso[list(sub).index(k)])},"
                    f"{'target' if k == it else 'comparison'}\n")
    for k in rows:
        fn = out / f"lc_{k}.ecsv"
        if fn.exists():
            continue
        lc = sess.lightcurve(int(k))
        lc.write(fn, overwrite=True)
        print(f"{name}: wrote {fn.name} ({len(lc)} rows)", flush=True)


if __name__ == "__main__":
    for n in (sys.argv[1:] or list(TARGETS)):
        fetch(n)
