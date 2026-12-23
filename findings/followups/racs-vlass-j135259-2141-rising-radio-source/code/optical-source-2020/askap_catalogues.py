"""RACS catalogue entries at J135259-2141, field spectral slopes, and the list of newer ASKAP images.

Usage: python askap_catalogues.py   (public CASDA TAP service, no login). Needs pyvo.
Writes racs_catalogue.csv, racs_slopes.json and askap_unmeasured.csv.
"""
import csv, json, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pyvo
from astropy.coordinates import SkyCoord
from astropy.time import Time

OUT = os.path.dirname(os.path.abspath(__file__))
T = SkyCoord(208.24703673, -21.69317152, unit="deg")
TAB = dict(low2=("racs_low2_v02", 887.5, "2022-04-05"), mid1=("racs_mid_components_v01", 1367.5, "2022-05-25"), high1=("racs_high_components_v01", 1655.5, "2022-01-21"))
CIRC = f"CIRCLE('ICRS',{T.ra.deg},{T.dec.deg},0.6)"


def q(s):
    return pyvo.dal.TAPService("https://casda.csiro.au/casda_vo_tools/tap").run_sync(s, maxrec=50000).to_table()


S = lambda t: SkyCoord(np.array(t["ra"], float), np.array(t["dec"], float), unit="deg")


def main():
    with ThreadPoolExecutor(4) as ex:
        obs = ex.submit(q, f"select obs_id,filename,t_min,t_exptime,em_min,em_max,quality_level,obs_collection from ivoa.obscore where 1=CONTAINS(POINT('ICRS',{T.ra.deg},{T.dec.deg}),s_region) and dataproduct_type='cube' and t_min>60650")
        cat = dict(zip(TAB, ex.map(lambda v: q(f"select * from AS110.{v[0]} where 1=CONTAINS(POINT('ICRS',ra,dec),{CIRC})"), TAB.values())))
        obs = obs.result()
    rows, tgt = [], {}
    for k, t in cat.items():
        i = int(np.argmin(S(t).separation(T).arcsec)); tgt[k] = i
        rows.append(dict(catalogue=TAB[k][0], freq_MHz=TAB[k][1], date=TAB[k][2], separation_arcsec=round(float(S(t)[i].separation(T).arcsec), 2),
                         **{c: round(float(t[c][i]), 3) for c in ("peak_flux", "e_peak_flux", "total_flux", "e_total_flux")}, s_code=str(t["s_code"][i])))
        print(rows[-1])
    with open(OUT + "/racs_catalogue.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
    res = {}
    for a, b in (("low2", "mid1"), ("mid1", "high1"), ("low2", "high1")):
        A, B, L = cat[a], cat[b], np.log(TAB[b][1] / TAB[a][1])
        j, s, _ = S(A).match_to_catalog_sky(S(B))
        sep = S(A).separation(T).arcsec
        al = np.array([np.log(float(B["peak_flux"][j[i]]) / float(A["peak_flux"][i])) / L for i in range(len(A))
                       if s[i].arcsec < 2.5 and str(A["s_code"][i]) == "S" and str(B["s_code"][j[i]]) == "S" and float(A["peak_flux"][i]) > 2 and sep[i] > 25])
        x, y = tgt[a], tgt[b]
        t = np.log(float(B["peak_flux"][y]) / float(A["peak_flux"][x])) / L
        e = np.hypot(float(A["e_peak_flux"][x]) / float(A["peak_flux"][x]), float(B["e_peak_flux"][y]) / float(B["peak_flux"][y])) / abs(L)
        res[a + "-" + b] = dict(alpha=round(float(t), 2), err=round(float(e), 2), field_median=round(float(np.median(al)), 2),
                                field_16_84=[round(float(v), 2) for v in np.percentile(al, [16, 84])], n_field=len(al), field_at_or_above=int((al >= t).sum()))
        print(a, b, res[a + "-" + b])
    json.dump(res, open(OUT + "/racs_slopes.json", "w", newline="\n"), indent=1)
    new = {}
    for r in obs:
        f = str(r["filename"])
        if f.startswith("image.i") and "taylor.0.restored" in f and "alt" not in f and "raw" not in f:
            new.setdefault(str(r["obs_id"]), dict(sbid=str(r["obs_id"]), date=Time(float(r["t_min"]), format="mjd").iso[:10], mjd=round(float(r["t_min"]), 2),
                freq_MHz=round(2 / (float(r["em_min"]) + float(r["em_max"])) * 299.792458) if r["em_max"] else "", exptime_s=round(float(r["t_exptime"])), quality=str(r["quality_level"]), project=str(r["obs_collection"])))
    new = sorted(new.values(), key=lambda r: r["mjd"])
    for r in new:
        print(r)
    with open(OUT + "/askap_unmeasured.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, new[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(new)


if __name__ == "__main__":
    main()
