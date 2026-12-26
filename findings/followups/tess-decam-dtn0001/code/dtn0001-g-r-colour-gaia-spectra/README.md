Order: fetch frames, `gavo.py` (spectra), `phot.py FRAME`, `final.py`, `injpos.py`, `phot.py g18 SEED` and `phot.py r18 SEED` (seeds 0-2), `injres.py`, `controls.py`, `plate2.py`, `plate3.py`, `fig.py`.
Frames: one CCD each from `https://astroarchive.noirlab.edu/api/retrieve/MD5/?hdus=0,N` saved as `raw/NAME.fits.fz`:
- g18c f79afed1968aa09e3e11a61223950e4e N=43; r18c 1677a425b258056164a6b98326334289 N=43; Y18c 362bbde4bce164ca02d4e539233eb7cf N=50
- r13a 3495076a217f10b9483aa22646343813 N=16; r13b 59852172c887c47ccc1c1e3e96e85bec N=16
- r19a 8414d0378a9a3fd60a240ce30b7fb0f7, r19b e01bafcf1d5e8377648c587165a04bb6, r19c 97616f72de0c586d27d87182652ff2cc N=4
- blank-sky checks bg19 4d6bf62ef5a3129a50f8cee3dd9f531c, br19 77666ae6cde41cf9f2eb91476e31fe96 N=43
Other inputs: masks (`ood` files) of the same exposures; Gaia DR3 sources (ESA archive); DECam filter curves (SVO); DECaPS DR2 stars from J. Gao's repository; DSS1 red and blue (SkyView); SDSS DR16 stars (VizieR V/154).
