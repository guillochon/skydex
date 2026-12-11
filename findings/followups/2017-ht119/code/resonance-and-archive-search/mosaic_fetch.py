"""Download one amplifier extension (and the primary header) of every public raw Mosaic-II frame of
2009-06-24/26 near the 2017 HT119 path: the target frames and the frames that build a sky flat.

    python mosaic_fetch.py <noirlab.json> <out_dir> <ext>
"""
import json, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

URL = "https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus=0,{ext}"
UA = {"User-Agent": "skydex-precovery"}


def get(job):
    md5, name, ext, out = job
    f = out / f"{name.replace('.fits.fz', '')}_e{ext}.fits"
    if f.exists():
        return name, "cached"
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL.format(md5=md5, ext=ext), headers=UA),
                                        timeout=600) as r:
                buf = r.read()
            if buf[:6] != b"SIMPLE":
                return name, "not FITS"
            f.write_bytes(buf)
            return name, f"{len(buf)} bytes"
        except Exception as e:     # noqa: BLE001
            err = e
            time.sleep(10 * (k + 1))
    return name, f"failed {err}"


def main():
    rows = json.load(open(sys.argv[1]))
    out = Path(sys.argv[2])
    ext = int(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    jobs = [(r["md5sum"], r["archive_filename"].split("/")[-1], ext, out) for r in rows
            if r["instrument"] == "mosaic_2" and r["proc_type"] == "raw" and r["obs_type"] == "object"
            and (r.get("dateobs_center") or "")[:10] in ("2009-06-24", "2009-06-25", "2009-06-26")]
    with ThreadPoolExecutor(max_workers=4) as ex:
        for name, res in ex.map(get, jobs):
            print(name, res, flush=True)


if __name__ == "__main__":
    main()
