"""Fetch DASCH plate cutouts around the target for the 1949-1950 Harvard RB plates shown in the figure.

The cutouts go to dasch_sess/cutouts/ (daschlab's cache; not committed). make_figure.py draws them if
they are present. Run after dasch_fetch.py.

Run: uv run --no-project -q --with daschlab python dasch_cutouts.py
"""
from pathlib import Path

import daschlab
import numpy as np
from astropy.coordinates import SkyCoord

HERE = Path(__file__).resolve().parent
PLATES = [("rb", 16384), ("rb", 16464), ("rb", 16660), ("rb", 16726)]


def main():
    sess = daschlab.open_session(str(HERE / "dasch_sess"))
    sess.select_target(coords=SkyCoord(236.9690791, -1.4991597, unit="deg"))
    sess.select_refcat("apass")
    ex = sess.exposures()
    ser = np.asarray(ex["series"]).astype(str)
    num = np.asarray(ex["platenum"]).astype(int)
    for s, n in PLATES:
        i = int(np.where((ser == s) & (num == n))[0][0])
        print(s, n, sess.cutout(i))


if __name__ == "__main__":
    main()
