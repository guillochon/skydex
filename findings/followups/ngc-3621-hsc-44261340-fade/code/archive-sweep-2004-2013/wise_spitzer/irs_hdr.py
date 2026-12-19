import glob
from astropy.io import fits
for f in sorted(glob.glob("data/irs/*_bcd.fits"))[:3] + sorted(glob.glob("data/SPITZER_S0*raw.fits"))[:1]:
    h = fits.getheader(f)
    print(f); print(repr(h)[:100000] if f.endswith("0000_0000_7_bcd.fits") and "S0" in f else "")
    for k in ("OBJECT","AORLABEL","AOT_TYPE","FOVID","FOVNAME","RA_RQST","DEC_RQST","RA_SLT","DEC_SLT","PA_SLT","RA_FOV","DEC_FOV","CMDRA","CMDDEC","STEPSPAR","STEPSPER","STEPPAR","STEPPER","SIZESPAR","SIZESPER","EXPID","DCENUM","DATE_OBS","TGT_NUM","CYCLES"):
        print("  ", k, h.get(k))
