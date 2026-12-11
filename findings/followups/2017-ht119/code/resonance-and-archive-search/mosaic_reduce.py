"""Reduce one amplifier of raw 2009 Mosaic-II frames: overscan subtraction, trim, sky flat (median of
all the night's 20-100 s frames, each normalised; stars removed by the median over many pointings).

    python mosaic_reduce.py <raw_dir> <out_dir> <ext> <target_frame> [<target_frame> ...]
Writes <out_dir>/<frame>_red.npz (image in ADU, header JSON) and flat.npz.
"""
import json, sys
from pathlib import Path
import numpy as np
from astropy.io import fits


def sec(s):
    a, b = s.strip("[]").split(",")
    x0, x1 = (int(v) for v in a.split(":"))
    y0, y1 = (int(v) for v in b.split(":"))
    return slice(y0 - 1, y1), slice(x0 - 1, x1)


def load(f):
    with fits.open(f) as h:
        p, e = h[0].header, h[1].header
        d = h[1].data.astype(np.float64)
    by, bx = sec(e["BIASSEC"])
    d = d - np.median(d[by, bx], axis=1)[:, None]
    ty, tx = sec(e["TRIMSEC"])
    hdr = {k: str(v) for k, v in list(p.items()) + list(e.items()) if k not in ("COMMENT", "HISTORY", "")}
    hdr["TRIM_X0"], hdr["TRIM_Y0"] = tx.start, ty.start
    return d[ty, tx], hdr


def main():
    raw, out, ext = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
    targets = set(sys.argv[4:])
    out.mkdir(parents=True, exist_ok=True)
    frames = sorted(raw.glob(f"*_e{ext}.fits"))
    norm = []
    for f in frames:
        d, h = load(f)
        m = np.median(d)
        if m > 50:
            norm.append(d / m)
    flat = np.median(np.array(norm), axis=0)
    flat /= np.median(flat)
    np.savez_compressed(out / "flat.npz", flat=flat.astype(np.float32), n=len(norm))
    print(f"flat from {len(norm)} frames; flat rms {np.std(flat):.3f}")
    for f in frames:
        name = f.name.split("_e")[0]
        if name not in targets:
            continue
        d, h = load(f)
        r = d / flat
        np.savez_compressed(out / f"{name}_red.npz", img=r.astype(np.float32), hdr=json.dumps(h))
        print(name, h["DATE-OBS"], h["EXPTIME"], f"sky {np.median(r):.0f} ADU")


if __name__ == "__main__":
    main()
