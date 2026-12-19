"""Header-based footprint check of every ESO raw frame (science + acquisition) near HSC 44261340 in 2004.4-2013.0.
Reads headers saved by fetch_headers.py (primary + extension headers from archive.eso.org/hdr).
Writes header_coverage.csv (one row per frame/extension) and prints a per-dataset summary."""
import glob, re, os, warnings, numpy as np, pandas as pd
from astropy.io.fits import Header
from astropy.wcs import WCS
warnings.filterwarnings("ignore")
RA, DEC = 169.553735, -32.828286
cosd = np.cos(np.radians(DEC))
def sep(ra, dec): return 3600*np.hypot((ra-RA)*cosd, dec-DEC)
def split_headers(txt):
    blocks, cur = [], []
    for line in txt.splitlines():
        if line.startswith("XTENSION") and cur: blocks.append(cur); cur = []
        cur.append(line)
    blocks.append(cur)
    out = []
    for b in blocks:
        h = Header()
        for l in b:
            try: h.append(Header.fromstring(l.ljust(80)[:80]).cards[0]) if l.strip() and not l.startswith("END") else None
            except Exception: pass
        out.append(h)
    return out
rows = []
for f in sorted(glob.glob("hdrs/*.hdr")):
    dp = os.path.basename(f)[:-4]
    hs = split_headers(open(f, encoding="utf-8").read()); h0 = hs[0]
    inst = h0.get("INSTRUME", ""); tech = h0.get("HIERARCH ESO DPR TECH", ""); catg = h0.get("HIERARCH ESO DPR CATG", "")
    base = dict(dp_id=dp, instrument=inst, catg=catg, tech=tech, type=h0.get("HIERARCH ESO DPR TYPE", ""), date=h0.get("DATE-OBS", ""),
                exptime=h0.get("EXPTIME"), obs_name=h0.get("HIERARCH ESO OBS NAME", ""), prog=h0.get("HIERARCH ESO OBS PROG ID", ""),
                filt=h0.get("HIERARCH ESO INS FILT1 NAME", h0.get("HIERARCH ESO INS FILT NAME", "")),
                point_sep=sep(h0.get("RA", np.nan), h0.get("DEC", np.nan)))
    verdict, note = "?", ""
    if inst.startswith("FORS2") and tech in ("MXU", "MOS"):
        best = 1e9
        n = 0
        for k in h0:
            m = re.match(r"(?:HIERARCH )?ESO INS MOS(\d+) RA$", k)
            if not m: continue
            i = m.group(1); n += 1
            s = sep(h0[k], h0[f"HIERARCH ESO INS MOS{i} DEC"]); L = h0.get(f"HIERARCH ESO INS MOS{i} LEN", 0)
            best = min(best, s - L/2)
        verdict = "slit" if best < 1 else "no"
        note = f"{n} slitlets; target is {best:.1f}\" beyond the nearest slit end/centre (conservative: distance to slit centre minus half-length)"
    if base["date"] < "2009" and False: pass
    if verdict == "?" and any("CRVAL1" in h and h.get("NAXIS", 0) == 2 for h in hs) and inst not in ("SINFONI", "GIRAFFE", "UVES", "XSHOOTER", "APEXBOL", "NAOS+CONICA", "WFI"):
        for k, h in enumerate(hs):
            if "CRVAL1" not in h or h.get("NAXIS", 0) != 2: continue
            hh = h.copy()
            for key in ("CTYPE1", "CTYPE2"):
                if key not in hh: hh[key] = "RA---TAN" if key.endswith("1") else "DEC--TAN"
            try: w = WCS(hh); x, y = w.all_world2pix(RA, DEC, 0)
            except Exception: continue
            nx, ny = h["NAXIS1"], h["NAXIS2"]
            on = (0 <= x < nx) and (0 <= y < ny)
            edge = min(x, y, nx-1-x, ny-1-y)
            scale = 3600*np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
            r = dict(base, ext=k, chip=h.get("EXTNAME", h0.get("HIERARCH ESO DET CHIP1 ID", "")), x=float(x), y=float(y), nx=nx, ny=ny,
                     edge_arcsec=float(edge*scale), verdict="ON" if on else "off", note="header WCS")
            rows.append(r)
        continue
    if inst == "NAOS+CONICA":
        fov = 1024*abs(h0.get("CD1_1", 3.7e-6))*3600
        verdict = "no"; note = f"camera {h0.get('HIERARCH ESO INS OPTI7 NAME')}, FOV {fov:.0f}\"; pointing {base['point_sep']:.0f}\" from target"
    elif inst == "SINFONI":
        sc = float(h0.get("HIERARCH ESO INS OPTI1 NAME", "0.25")); fov = 32*sc*2 if sc < 0.3 else 8
        verdict = "no" if base["point_sep"] > fov else "check"; note = f"IFU {fov:.1f}\" square (scale {sc}); pointing {base['point_sep']:.0f}\" away"
    elif inst == "GIRAFFE":
        verdict = "no" if base["point_sep"] > 15 else "check"; note = f"mode {h0.get('HIERARCH ESO INS MODE')} (ARGUS 11.5\"x7.3\" max); pointing {base['point_sep']:.0f}\" away; sky fibres listed in OzPoz table"
    elif inst == "UVES":
        verdict = "no" if base["point_sep"] > 15 else "check"; note = f"slit <=12\" long; pointing {base['point_sep']:.0f}\" away (target {h0.get('OBJECT')})"
    elif inst == "XSHOOTER":
        lim = 50 if catg == "ACQUISITION" else 6
        kind = "acq. camera 1.5 arcmin field" if catg == "ACQUISITION" else "11 arcsec slit"
        verdict = "no" if base["point_sep"] > lim else "check"; note = f"{kind}; pointing {base['point_sep']:.0f} arcsec away"
    elif inst == "WFI":
        verdict = "data"; note = f"no sky WCS in raw header; pointing {base['point_sep']:.0f} arcsec away; WFI 34' mosaic -> checked on data (wfi_check.py)"
    elif inst == "APEXBOL":
        verdict = "field"; note = f"LABOCA 11.4' array, OTF map centred {base['point_sep']:.0f}\" from target"
    rows.append(dict(base, verdict=verdict, note=note))
df = pd.DataFrame(rows); df.to_csv("header_coverage.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400); pd.set_option("display.max_colwidth", 120)
df["night"] = df.date.str[:10]
g = df.groupby(["instrument", "catg", "tech", "night", "filt", "verdict"], dropna=False).agg(n=("dp_id", "size"), exp=("exptime", "median"),
     edge=("edge_arcsec", "min") if "edge_arcsec" in df else ("dp_id", "size"), note=("note", "first"))
print(g.to_string())
