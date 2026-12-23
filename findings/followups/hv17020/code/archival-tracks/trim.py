"""Cut the two largest archive listings to what bears on this object, in place: DECam rows (noirlab.csv); image centres within 1.2 deg of
the prediction (cadc_direct.csv).   python trim.py"""
import csv
def cut(f, keep):
    R = list(csv.DictReader(open(f))); K = [r for r in R if keep(r)]; w = csv.DictWriter(open(f, "w", newline=""), list(R[0])); w.writeheader(); w.writerows(K); print(f, len(R), "->", len(K))
cut("noirlab.csv", lambda r: r["instrument"] == "decam" and r["proc"] == "instcal")
cut("cadc_direct.csv", lambda r: abs(float(r["dx_deg"])) < 1.2 and abs(float(r["dy_deg"])) < 1.2)
