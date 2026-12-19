"""Step A3: AllWISE (IRSA TAP), CatWISE2020 and unTimely (neo7, tile 1691m334, 16 epochs/band) sources within 10" of HSC 44261340.
unTimely fluxes are in Vega nanomaggies (m = 22.5 - 2.5 log10 flux); converted to uJy with F0(W1)=309.54 Jy, F0(W2)=171.79 Jy."""
import os, json, requests, numpy as np, pyvo
from astropy.table import Table, vstack
from astropy.coordinates import SkyCoord
import astropy.units as u
RA, DEC = 169.553735, -32.828286; S = SkyCoord(RA, DEC, unit="deg")
out = {}
i = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
for tab, cols in (("allwise_p3as_psd", "designation, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w3sigmpro, w4mpro, cc_flags, ext_flg, nb, na, w1flux, w1sigflux, w2flux, w2sigflux"),
                  ("catwise_2020", "source_name, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, ab_flags, nb, na")):
    try:
        t = i.run_sync(f"SELECT {cols} FROM {tab} WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},{10/3600}))=1").to_table()
        t["sep_arcsec"] = SkyCoord(t["ra"], t["dec"], unit="deg").separation(S).arcsec
        out[tab] = [{k: (float(r[k]) if np.issubdtype(type(r[k]), np.number) and r[k] is not np.ma.masked else str(r[k])) for k in t.colnames} for r in t]
        print(tab, len(t)); t.pprint(max_width=250)
    except Exception as e:
        out[tab] = f"ERR {e}"[:300]; print(tab, out[tab])
B = "https://portal.nersc.gov/project/cosmo/data/unwise/neo7/untimely-catalog/169/1691m334/"
os.makedirs("data/untimely", exist_ok=True)
F0 = {1: 309.54, 2: 171.79}
ut = []
for b in (1, 2):
    for e in range(16):
        f = f"data/untimely/1691m334_w{b}_e{e:03d}.cat.fits.gz"
        if not os.path.exists(f):
            r = requests.get(B + f.split("/")[-1], timeout=300); open(f, "wb").write(r.content)
        t = Table.read(f)
        mjd = np.nanmedian(t["MJDMEAN"]) if "MJDMEAN" in t.colnames else np.nan
        c = SkyCoord(t["ra"], t["dec"], unit="deg"); sep = c.separation(S).arcsec; m = sep < 10
        for r, s in zip(t[m], sep[m]):
            fl = float(r["flux"]); dfl = float(r["dflux"])
            ut.append(dict(band=f"W{b}", epoch=e, mjdmean=float(r["MJDMEAN"]) if "MJDMEAN" in t.colnames else float(mjd), ra=float(r["ra"]), dec=float(r["dec"]),
                           sep_arcsec=round(float(s), 2), flux_nmgy=fl, dflux_nmgy=dfl,
                           flux_uJy=round(fl * 1e-9 * F0[b] * 1e6, 1), dflux_uJy=round(dfl * 1e-9 * F0[b] * 1e6, 1),
                           primary=int(r["primary"]) if "primary" in t.colnames else None, flags_unwise=int(r["flags_unwise"]) if "flags_unwise" in t.colnames else None))
        if b == 1 and e == 0: print("unTimely columns:", t.colnames)
        print(f"W{b} e{e:03d} median MJD {mjd:.1f} n<10\" = {m.sum()}")
out["untimely_neo7_1691m334"] = ut
json.dump(out, open("wise_catalogs.json", "w"), indent=1, default=str)
for x in ut: print(x)
