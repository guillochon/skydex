from astroquery.gaia import Gaia
Gaia.ROW_LIMIT = -1
q = """SELECT source_id, ra, dec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, pmra, pmdec, astrometric_excess_noise
FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE(169.553735,-32.828286,0.25))"""
t = Gaia.launch_job_async(q).get_results(); t.write("gaia_dr3_15arcmin.csv", overwrite=True); print(len(t))
