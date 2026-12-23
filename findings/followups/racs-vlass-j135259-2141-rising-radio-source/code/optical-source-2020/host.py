"""Chance alignment with the galaxy, and luminosities over the Legacy DR10 photo-z range.

Usage: python host.py WORKDIR. Writes host.json. The photo-z (Zhou et al. method, DR10 table photo_z at the
Astro Data Lab, median 0.033, 95% 0.013-0.107) is typed in below. K correction is 1/(1+z) only.
"""
import json, os, sys
import numpy as np
from astropy.cosmology import Planck18
from astropy.table import Table

OUT = os.path.dirname(os.path.abspath(__file__))


def main(work):
    t = Table.read(work + "/tractor-2083m217.fits")
    t = t[t["brick_primary"]]
    g, r = (22.5 - 2.5 * np.log10(np.clip(np.asarray(t["flux_" + b]), 1e-3, None)) for b in "gr")
    area = (t["ra"].max() - t["ra"].min()) * np.cos(np.radians(-21.69)) * (t["dec"].max() - t["dec"].min())
    k = np.asarray(t["type"] != "PSF") & (r <= 20.1)
    p = lambda n: float(f"{1 - np.exp(-n / area * np.pi * (1.35 / 3600) ** 2):.1e}")
    res = dict(galaxies_r_below_20p1=int(k.sum()), area_deg2=round(float(area), 4), chance_within_1p35_arcsec=p(k.sum()),
               chance_blue_g_r_below_0p4=p((k & (g - r < .4)).sum()), by_redshift={})
    for z in (0.013, 0.033, 0.107):
        d = Planck18.luminosity_distance(z)
        K = 4 * np.pi * d.to_value("cm") ** 2 * 1e-26 / (1 + z)
        mu = 5 * np.log10(d.value * 1e5)
        res["by_redshift"][str(z)] = dict(dL_Mpc=round(d.value), M_z_optical_source=round(21.39 - .09 - mu, 1), M_r_galaxy=round(20.09 - .165 - mu, 1),
            L_1p37GHz_erg_s_Hz=float(f"{8.06 * K:.1e}"), nuLnu_1p37GHz_erg_s=float(f"{8.06 * K * 1.3675e9:.1e}"), L_3GHz_erg_s_Hz=float(f"{4.10 * K:.1e}"),
            offset_kpc=round(1.325 * Planck18.kpc_proper_per_arcmin(z).value / 60, 2))
    print(json.dumps(res, indent=1))
    json.dump(res, open(OUT + "/host.json", "w", newline="\n"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
