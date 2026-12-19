"""CRTS public transient list (http://nesssi.cacr.caltech.edu/catalina/transients.html) near HSC 44261340.
The list is an Aitoff sky plot (1198x600 px) with one clickable point per event and no coordinates. Calibrate
pixel -> sky with event pages (which give RA/Dec), pick events plotted near NGC 3621, then read their pages.
Downloads the list (catalina_transients.html) and caches event pages in crts_pages/ if missing. Writes crts_near.json."""
import re, json, numpy as np, requests
from pathlib import Path
import astropy.units as u
from astropy.coordinates import SkyCoord
HERE = Path(__file__).resolve().parent
src = HERE / "catalina_transients.html"
if not src.exists():  # 3.6 MB, not committed
    src.write_text(requests.get("http://nesssi.cacr.caltech.edu/catalina/transients.html", timeout=300).text, encoding="utf-8")
t = src.read_text(encoding="utf-8")
ev = re.findall(r"coords=\"(\d+),(\d+),\d+\"[^>]*showz\('(\d+)'\); javascript:showx\('([\d-]+)'\); javascript:showy\('([\d.]+)'\); javascript:showzz\('([^']*)'\)[^>]*window.open\('([^']+)'", t)
ev = [dict(x=int(a), y=int(b), id=c, date=d, mag=float(m), cls=z, url=w) for a, b, c, d, m, z, w in ev]
print(len(ev), "events", min(e["date"] for e in ev), max(e["date"] for e in ev))
def page(e):
    (HERE / "crts_pages").mkdir(exist_ok=True); f = HERE / "crts_pages" / (e["id"] + ".html")
    if not f.exists():
        f.write_text(requests.get(e["url"], timeout=60).text, encoding="utf-8")
    s = re.sub(r"<[^>]+>", " ", f.read_text(encoding="utf-8"))
    m = re.search(r"\bRA = ([\d.]+)\s+Dec = ([-+\d.]+)", s)
    return SkyCoord(float(m.group(1)), float(m.group(2)), unit="deg") if m else None
def aitoff(lon, lat):  # lon in rad wrapped to [-pi, pi]
    a = np.arccos(np.cos(lat) * np.cos(lon / 2)); sa = np.where(a == 0, 1, np.sinc(a / np.pi))
    return 2 * np.cos(lat) * np.sin(lon / 2) / sa, np.sin(lat) / sa
rng = np.random.default_rng(1); cal = [ev[i] for i in rng.choice(len(ev), 14, replace=False)]
pts = [(e, page(e)) for e in cal]; pts = [(e, c) for e, c in pts if c is not None]
print("calibrators:", len(pts))
best = None
for frame in ("galactic", "icrs"):
    for sign in (1, -1):
        for off in np.arange(0, 360, 1.0):
            X, Y = [], []
            for e, c in pts:
                cc = c.galactic if frame == "galactic" else c
                lon = np.deg2rad(((sign * (cc.spherical.lon.deg - off)) + 180) % 360 - 180); lat = cc.spherical.lat.rad
                X.append(aitoff(lon, lat)); Y.append((e["x"], e["y"]))
            A = np.array(X); P = np.array(Y, float)
            M = np.c_[A[:, 0], np.ones(len(A))]; cx = np.linalg.lstsq(M, P[:, 0], rcond=None)[0]
            M2 = np.c_[A[:, 1], np.ones(len(A))]; cy = np.linalg.lstsq(M2, P[:, 1], rcond=None)[0]
            res = np.hypot(M @ cx - P[:, 0], M2 @ cy - P[:, 1])
            if best is None or res.max() < best[0]: best = (res.max(), frame, sign, off, cx, cy)
r, frame, sign, off, cx, cy = best
print(f"fit: frame={frame} sign={sign} lon0={off} max residual {r:.1f} px")
T = SkyCoord(169.553735, -32.828286, unit="deg"); tt = T.galactic if frame == "galactic" else T
ax, ay = aitoff(np.deg2rad(((sign * (tt.spherical.lon.deg - off)) + 180) % 360 - 180), tt.spherical.lat.rad)
tx, ty = cx[0] * ax + cx[1], cy[0] * ay + cy[1]; print("NGC 3621 plotted at", round(float(tx), 1), round(float(ty), 1))
near = [e for e in ev if np.hypot(e["x"] - tx, e["y"] - ty) <= max(12, 3 * r)]
print(len(near), "events plotted within", max(12, 3 * r), "px")
out = []
for e in near:
    c = page(e); sep = c.separation(T).arcmin if c is not None else None
    out.append(dict(e, ra=c.ra.deg if c else None, dec=c.dec.deg if c else None, sep_arcmin=sep)); print(e["id"], e["date"], e["mag"], e["cls"], None if sep is None else round(sep, 1), "arcmin")
(HERE / "crts_near.json").write_text(json.dumps(dict(fit=dict(frame=frame, max_resid_px=float(r)), target_px=[float(tx), float(ty)], events=out), indent=1))
