"""NOIRLab Astro Data Archive: every public image (any instrument) whose pointing lies near the predicted
path of 2017 HT119, one search per year, all instruments.

    python noirlab_search.py <yearly.csv> <out.json> Y1 Y2
"""
import csv, json, sys, time, urllib.request

ADV = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=50000"
UA = {"User-Agent": "skydex-precovery", "Content-Type": "application/json"}
PAD = 1.3     # deg around the yearly path (largest field: DECam / Mosaic radius ~0.4-1.1 deg)


def post(body):
    req = urllib.request.Request(ADV, data=json.dumps(body).encode(), headers=UA)
    with urllib.request.urlopen(req, timeout=600) as f:
        return json.loads(f.read())


def main():
    yearly, out, y1, y2 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    path = {int(r["utc"][:4]): (float(r["ra_deg"]), float(r["dec_deg"])) for r in csv.DictReader(open(yearly))}
    rows = []
    for y in range(y1, y2 + 1):
        ras = [path[k][0] for k in (y, y + 1) if k in path]
        decs = [path[k][1] for k in (y, y + 1) if k in path]
        pad_ra = PAD / 0.84
        body = dict(outfields=["md5sum", "archive_filename", "instrument", "telescope", "proc_type", "prod_type",
                               "obs_type", "ra_center", "dec_center", "dateobs_center", "exposure", "ifilter",
                               "release_date", "proposal"],
                    search=[["caldat", f"{y}-01-01", f"{y}-12-31"],
                            ["ra_center", min(ras) - pad_ra - 0.6, max(ras) + pad_ra + 0.6],
                            ["dec_center", min(decs) - PAD, max(decs) + PAD]])
        try:
            res = post(body)[1:]
        except Exception as e:        # noqa: BLE001
            print(y, "failed", e)
            continue
        print(y, len(res))
        rows += res
        time.sleep(0.5)
    json.dump(rows, open(out, "w"))


if __name__ == "__main__":
    main()
