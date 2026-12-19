"""Part B IRS: did any slit of SINGS IrsMap AOR 9486592 (2006-02-01) cover HSC 44261340?
For every BCD (SL ch0, LL ch2), take the targeted-slit (RA_SLT/DEC_SLT/PA_SLT) and the non-targeted slit
(RA_XSLT/DEC_XSLT/PA_XSLT) centres and compute the star's offset along and across the slit.
Slit sizes (IRS handbook): SL1 3.7"x57", SL2 3.6"x57"; LL1 10.7"x168", LL2 10.5"x168"."""
import glob, json, numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
S = SkyCoord(169.553735, -32.828286, unit="deg")
DIMS = {"LL_module": (10.7, 2 * 168.0 + 25.0), "Short-Lo_1st": (3.7, 57.0), "Short-Lo_2nd": (3.6, 57.0), "Long-Lo_1st": (10.7, 168.0), "Long-Lo_2nd": (10.5, 168.0)}
def other(fov):
    return fov.replace("1st", "XX").replace("2nd", "1st").replace("XX", "2nd")
rows = []
for f in sorted(glob.glob("data/irs/SPITZER_S*_bcd.fits")):
    h = fits.getheader(f)
    fov = h["FOVNAME"]
    if "Module_Center" in fov:  # LL pointed at module centre; LL1/LL2 are collinear either side -> treat as one long slit (crude; cube check is definitive)
        slits = (("LL_module_centre", h["RA_SLT"], h["DEC_SLT"], h["PA_SLT"], "LL_module"),)
    else:
        key = [k for k in DIMS if k in fov][0]
        slits = (("targeted", h["RA_SLT"], h["DEC_SLT"], h["PA_SLT"], key), ("other", h["RA_XSLT"], h["DEC_XSLT"], h["PA_XSLT"], other(key)))
    for lab, ra, de, pa, k in slits:
        C = SkyCoord(ra, de, unit="deg")
        sep = C.separation(S).arcsec; ang = C.position_angle(S).deg
        d = np.radians(ang - pa)
        par, perp = sep * np.cos(d), sep * np.sin(d)
        w, L = DIMS[k]
        rows.append(dict(file=f.split("\\")[-1].split("/")[-1], ch=h["CHNLNUM"], expid=h["EXPID"], fov=fov, slit=k, which=lab,
                         date=h["DATE_OBS"], ra=ra, dec=de, pa=pa, sep=sep, par=par, perp=perp,
                         inside=bool(abs(perp) <= w / 2 and abs(par) <= L / 2)))
h0 = fits.getheader(sorted(glob.glob("data/irs/SPITZER_S0*_bcd.fits"))[0])
summary = {"aorkey": h0["AORKEY"], "aorlabel": h0["AORLABEL"], "aot": h0["AOT_TYPE"], "object": h0["OBJECT"],
           "ra_ref_commanded": h0["RA_REF"], "dec_ref_commanded": h0["DEC_REF"],
           "steps_par": h0["STEPSPAR"], "steps_perp": h0["STEPSPER"], "step_perp_arcsec": h0["SIZEPER"], "step_par_arcsec": h0["SIZEPAR"],
           "ref_to_star_arcsec": float(SkyCoord(h0["RA_REF"], h0["DEC_REF"], unit="deg").separation(S).arcsec)}
for k in DIMS:
    for lab in ("targeted", "other", "LL_module_centre"):
        r = [x for x in rows if x["slit"] == k and x["which"] == lab]
        if not r: continue
        best = min(r, key=lambda x: max(abs(x["perp"]) - DIMS[k][0] / 2, abs(x["par"]) - DIMS[k][1] / 2))
        summary[f"{k}_{lab}"] = dict(n_exp=len(r), n_inside=sum(x["inside"] for x in r),
            min_abs_perp=round(min(abs(x["perp"]) for x in r), 2), par_range=[round(min(x["par"] for x in r), 1), round(max(x["par"] for x in r), 1)],
            perp_range=[round(min(x["perp"] for x in r), 1), round(max(x["perp"] for x in r), 1)],
            closest=dict(file=best["file"], par=round(best["par"], 2), perp=round(best["perp"], 2), inside=best["inside"]))
print(json.dumps(summary, indent=1))
json.dump(dict(summary=summary, rows=rows), open("irs_slit_check.json", "w"), indent=1, default=float)
