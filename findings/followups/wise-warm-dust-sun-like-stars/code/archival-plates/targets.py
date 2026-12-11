"""The four stars, with Gaia DR3 positions (epoch 2016.0), G, BP-RP and synthetic Johnson B and V.

Values from the Gaia DR3 archive (gaiadr3.gaia_source joined to gaiadr3.synthetic_photometry_gspc),
queried on 2026-12-10.
"""

TARGETS = {
    "J0528+7810": dict(source_id=552588812974325120, ra=82.08815909968187, dec=78.17419854841854,
                       g=14.430, bp_rp=0.882, b=15.286, v=14.612),
    "J0623+0053": dict(source_id=3123364302861180032, ra=95.82889693242724, dec=0.8964640159650044,
                       g=14.288, bp_rp=1.023, b=15.354, v=14.521),
    "J1655-5949": dict(source_id=5914805003276584832, ra=253.76134721319127, dec=-59.81758682274046,
                       g=12.674, bp_rp=1.026, b=13.737, v=12.900),
    "J2221-0909": dict(source_id=2615318634369233024, ra=335.4666659222097, dec=-9.159663177932812,
                       g=13.551, bp_rp=0.900, b=14.446, v=13.740),
}
