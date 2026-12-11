"""Draft ADES PSV (version 2022) of the new SDSS and PS1 positions.
A draft only: nothing is sent to the MPC. -> 2022tw58_precovery_ades.psv"""
import json


def block(name, items):
    return [f"# {name}"] + [f"! {k} {v}" for k, v in items]


def table(rows, fields):
    w = {f: max(len(f), *(len(r[f]) for r in rows)) for f in fields}
    return ["|".join(f.ljust(w[f]) for f in fields)] + ["|".join(r[f].rjust(w[f]) for f in fields) for r in rows]



COL = dict(g=0.45, r=-0.20, i=-0.45, z=-0.55)
STN = {
    "645": dict(name="Apache Point-Sloan Digital Sky Survey", observers="Sloan Digital Sky Survey",
                telescope=[("design", "Reflector"), ("aperture", "2.5"), ("detector", "CCD"), ("name", "SDSS 2.5-m")]),
    "F51": dict(name="Pan-STARRS 1, Haleakala", observers="Pan-STARRS1 Survey",
                telescope=[("design", "Reflector"), ("aperture", "1.8"), ("detector", "CCD"), ("name", "Pan-STARRS1")]),
}
SOFT = {"645": "SDSS DR17 frames; PSF fit; local linear solution on Gaia DR3 (proper motions to epoch)",
        "F51": "PS1 DR2 warps minus stacks, per-night shift-and-stack; local linear solution on Gaia DR3"}
rows = []
for o in json.load(open("new_obs.json")):
    band = o["band"] if len(o["band"]) == 1 else ""
    mag = ""
    if band and o.get("mag"):
        mag = f"{o['mag'] + (COL[band] if o['stn'] == 'F51' else 0):.2f}"   # PS1 stacks are V-equivalent
    rows.append(dict(provID="2022 TW58", mode="CCD", stn=o["stn"], obsTime=o["utc"][:23] + "Z",
                     ra=f"{o['ra']:.7f}", dec=f"{o['dec']:+.7f}", rmsRA=f"{o['sig_ra']:.3f}", rmsDec=f"{o['sig_dec']:.3f}",
                     astCat="Gaia3", mag=mag, band=band, remarks=o["remarks"]))
F = ["provID", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "mag", "band", "remarks"]
out = ["# version=2022"]
for stn in ("645", "F51"):
    a = STN[stn]
    out += block("observatory", [("mpcCode", stn), ("name", a["name"])])
    out += block("submitter", [("name", "J. Guillochon"), ("institution", "independent")])
    out += block("observers", [("name", a["observers"])])
    out += block("measurers", [("name", "J. Guillochon")])
    out += block("telescope", a["telescope"])
    out += block("software", [("astrometry", SOFT[stn])])
    out += ["# comment", "! line Archival precovery measurements; DRAFT, not submitted"]
    out += table([r for r in rows if r["stn"] == stn], F)
open("2022tw58_precovery_ades.psv", "w").write("\n".join(out) + "\n")
print("\n".join(out))
