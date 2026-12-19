"""Catalina Surveys (CSDR3) at HSC 44261340: image coverage (getcsssiap.cgi), catalogued light curves within
0.25' (photcat) and orphan detections, i.e. single-epoch detections not matched to a catalogued source, within
0.25' (orphancat). Multipart POSTs to http://nunuku.caltech.edu/cgi-bin/. Raw replies saved as catalina_*.txt.
Run: uv run --no-project -q --with requests python catalina.py"""
import requests, re
from pathlib import Path
HERE = Path(__file__).resolve().parent
RA, DEC = 169.553735, -32.828286
B = "http://nunuku.caltech.edu/cgi-bin/"
def post(cgi, fields):
    return requests.post(B + cgi, files={k: (None, str(v)) for k, v in fields.items()}, timeout=300)
jobs = {
 "siap": ("getcsssiap.cgi", {"RA": RA, "Dec": DEC, "Rad": 0.01, "OUT": "csv", ".submit": "Submit"}),
 "photcat": ("getcssconedb_release_imgN.cgi", {"RADec": f"{RA} {DEC}", "Rad": 0.25, "IMG": "nun", "DB": "photcat", "OUT": "csv", "SHORT": "short", ".submit": "Submit"}),
 "orphancat": ("getcssconedb_release_imgN.cgi", {"RADec": f"{RA} {DEC}", "Rad": 0.25, "IMG": "nun", "DB": "orphancat", "OUT": "csv", "SHORT": "short", ".submit": "Submit"}),
}
for k, (cgi, f) in jobs.items():
    r = post(cgi, f)
    (HERE / f"catalina_{k}.html").write_text(r.text, encoding="utf-8")
    print("==", k, r.status_code, len(r.text))
    print(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", r.text))[:1200])
    for l in re.findall(r'(?:href|src)="([^"]+)"', r.text):
        if any(s in l.lower() for s in ("csv", "tmp", "txt", "vot", "dat")):
            print("  link:", l)

# coverage CSV linked from the SIAP reply
m = re.search(r"(http://nesssi\.cacr\.caltech\.edu/DataRelease/upload/[^']+\.csv)", (HERE / "catalina_siap.html").read_text(encoding="utf-8"))
if m:
    csv = requests.get(m.group(1), timeout=300).text
    (HERE / "catalina_coverage.csv").write_text(csv, encoding="utf-8")
    print("coverage rows:", len(csv.splitlines()) - 1)
for db in ("photcat", "orphancat"):
    r = post("getcssconedb_release_imgN.cgi", {"RADec": f"{RA} {DEC}", "Rad": 0.25, "IMG": "nun", "DB": db, "OUT": "web", "SHORT": "short", ".submit": "Submit"})
    (HERE / f"catalina_{db}_web.html").write_text(r.text, encoding="utf-8")
    body = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", r.text))
    print("==", db, "web", len(r.text), body[-800:])
