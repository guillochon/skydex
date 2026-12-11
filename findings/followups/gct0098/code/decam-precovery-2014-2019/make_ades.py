"""Write the new GCT0098 positions as a draft ADES PSV (version 2017), one block per program and observer team, in the
layout of the discovery file. Nothing is sent anywhere.

    python make_ades.py decam_meas.json nsc_match.json out.psv out.csv [hsc_meas.json]

Accepted image measurements: S/N_fit >= 5 on a single DECam CCD, position tied to Gaia DR3 (astCat Gaia3).
obsTime = DATE-OBS + 0.53 s + EXPTIME/2, as in the discovery file. rmsRA = rmsDec = max(fit error, 0.05").
One NSC DR2 catalogue position (astCat Gaia2) is used where the image stamp reached the CCD edge; its time is the
NSC exposure start + 0.53 s + EXPTIME/2.
"""
import csv
import json
import sys
from collections import OrderedDict

from astropy.io import fits
from astropy.time import Time, TimeDelta

ACCEPT = ["c4d_141230_065854_ooi_r_ls9", "c4d_141230_070410_ooi_g_ls9", "c4d_181016_085457_ooi_z_ls9",
          "c4d_181104_070735_ooi_r_ls9", "c4d_181230_061536_ooi_z_ls9", "c4d_190306_010325_ooi_r_ls9"]
NSC_ROWS = {"c4d_190102_040307_ooi_g_ls9": dict(exptime=108.0)}
PROGRAM = {"2014B-0404": "DECaLS, DECam Legacy Survey of the SDSS Equatorial Sky, NOIRLab prop. 2014B-0404 (PI D. Schlegel)"}


def initials(names):
    out = []
    for n in names.split(","):
        p = n.strip().split()
        out.append(" ".join([x[0] + "." for x in p[:-1]] + [p[-1]]))
    return out


meas = json.load(open(sys.argv[1]))
nsc = json.load(open(sys.argv[2]))
rows = []
for m in meas:
    key = m["file"].replace(".fits.fz", "")
    if key not in ACCEPT:
        continue
    assert m["status"] == "measured" and m["snr_fit"] >= 5, key
    h0 = fits.getheader(m["path"], 0)
    t = Time(h0["DATE-OBS"], scale="utc") + TimeDelta(0.53 + h0["EXPTIME"] / 2, format="sec")
    rows.append(dict(src=key, obsTime=t.isot[:23] + "Z", ra=m["ra"], dec=m["dec"], rms=max(m["sx"], 0.05),
                     astCat="Gaia3", propid=h0["PROPID"], observer=h0["OBSERVER"], band=h0["FILTER"][0],
                     snr=m["snr_fit"], method="forced PSF fit on the CCD (OrbitSift v0.1.0 images.measure), Gaia DR3 tie"))
HSC_REJECT = []          # HSC files left out (none)
if len(sys.argv) > 5:
    for m in json.load(open(sys.argv[5])):
        if m.get("status") != "measured" or m["file"] in HSC_REJECT:
            continue
        assert m["snr_fit"] >= 5 and m["n_intrp"] == 0, m["file"]
        t = Time(m["mid"], format="mjd", scale="utc")
        rows.append(dict(src=m["file"], obsTime=t.isot[:23] + "Z", ra=m["ra"], dec=m["dec"], rms=max(m["sx"], m["sy"], 0.05),
                         astCat="Gaia3", propid="HSC-SSP", observer="HSC-SSP", band=m["filter"].replace("HSC-", ""),
                         snr=m["snr_fit"], stn="T09",
                         method="forced PSF fit on the HSC-SSP PDR3 CORR CCD (OrbitSift v0.1.0 images.measure), Gaia DR3 tie"))
for e in nsc:
    if e["exposure"] in NSC_ROWS:
        c = e["nearest"][0]
        path = [m["path"] for m in meas if m["file"].startswith(e["exposure"][:22]) and m.get("path")]
        h0 = fits.getheader(path[0], 0) if path else None
        t = Time(c["mjd"], format="mjd", scale="utc") + TimeDelta(0.53 + NSC_ROWS[e["exposure"]]["exptime"] / 2, format="sec")
        rows.append(dict(src=e["exposure"], obsTime=t.isot[:23] + "Z", ra=c["ra"], dec=c["dec"], rms=max(c["err"], 0.05),
                         astCat="Gaia2", propid="2014B-0404", observer=h0["OBSERVER"] if h0 else "Jeffrey Newman, Aaron Meisner",
                         band=c["band"], snr=1.0857 / c["magerr"], method="NOIRLab Source Catalog DR2 measurement " + c["id"]))
rows.sort(key=lambda r: r["obsTime"])
blocks = OrderedDict()
for r in rows:
    blocks.setdefault((r["propid"], r["observer"]), []).append(r)
L = ["# version=2017"]
for (prop, obsr), rr in blocks.items():
    stn = rr[0].get("stn", "W84")
    L += ["# observatory", f"! mpcCode {stn}", "# submitter", "! name J. Guillochon", "# observers"]
    L += ["! name HSC-SSP Collaboration"] if stn == "T09" else [f"! name {n}" for n in initials(obsr)]
    L += ["# measurers", "! name J. Guillochon", "# telescope", "! design Reflector",
          f"! aperture {'8.2' if stn == 'T09' else '4.0'}", "! detector CCD", "# comment"]
    if stn == "T09":
        L += ["! line Archival Subaru HSC images: HSC-SSP PDR3 Wide calibrated CCDs (Aihara et al. 2022, PASJ 74, 247)."]
    else:
        L += [f"! line Archival DECam images (CTIO Blanco 4m): {PROGRAM.get(prop, 'NOIRLab prop. ' + prop)}."]
    if any(r["astCat"] == "Gaia3" for r in rr):
        L += ["! line Positions from PSF fits on single exposures tied to Gaia DR3 field stars (astCat Gaia3)."]
    if any(r["astCat"] == "Gaia2" for r in rr):
        L += ["! line NOIRLab Source Catalog DR2 position (astCat Gaia2)."]
    L += ["! line obsTime = mean of MJD-STR and MJD-END (UTC). No magnitudes reported." if stn == "T09" else
          "! line obsTime = DATE-OBS + 0.53 s + EXPTIME/2. No magnitudes reported.",
          "trkSub|mode|stn|obsTime|ra|dec|rmsRA|rmsDec|astCat"]
    for r in rr:
        L.append(f"GCT0098|CCD|{stn}|{r['obsTime']}|{r['ra']:.7f}|{r['dec']:+.7f}|{r['rms']:.3f}|{r['rms']:.3f}|{r['astCat']}")
open(sys.argv[3], "w", newline="\n").write("\n".join(L) + "\n")
with open(sys.argv[4], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["obsTime", "stn", "ra", "dec", "rms", "astCat", "band", "snr", "src", "propid", "method"])
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{r[k]:.7f}" if k in ("ra", "dec") else f"{r[k]:.3f}" if k in ("rms", "snr") else r.get(k, "W84")) for k in w.fieldnames})
print("\n".join(L))
