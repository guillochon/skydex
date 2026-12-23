"""Exposure list, APASS reference stars, Gaia field catalogue and DASCH DR7 cutouts (needs daschlab, astroquery).
Run `python fetch.py`, which starts 4 polite workers. About 5,350 cutouts, 7 GB. Resumable: daschlab keeps what it has."""
import sys,io,time,contextlib,subprocess
import daschlab,numpy as np
from astropy.coordinates import SkyCoord
if len(sys.argv)==1:
    import os
    from astroquery.gaia import Gaia
    s=daschlab.open_session('sess'); s.select_target(coords=SkyCoord(229.46953907,-61.95451675,unit='deg')); s.select_refcat('apass')
    s.exposures().write('exposures.ecsv',overwrite=True); s.refcat().write('refcat.ecsv',overwrite=True)
    os.makedirs('gaia',exist_ok=True); Gaia.ROW_LIMIT=-1
    Gaia.launch_job_async("select source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,ruwe,phot_g_mean_mag as g,phot_bp_mean_mag as bp,phot_rp_mean_mag as rp from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',229.46953907,-61.95451675,0.25)) and phot_g_mean_mag<18").get_results().write('gaia/field.ecsv',overwrite=True)
    for p in [subprocess.Popen([sys.executable,__file__,str(k)]) for k in range(4)]: p.wait()
else:
    k=int(sys.argv[1]); s=daschlab.open_session('sess'); e=s.exposures()
    ids=np.where(np.ma.asarray(e['wcssource']).filled('--').astype(str)=='imwcs')[0][k::4]
    for i in ids:
        for t in range(4):
            try:
                with contextlib.redirect_stdout(io.StringIO()): p=s.cutout(int(i))
            except Exception: p=None
            if p: break
            time.sleep(5*(t+1))
        else: print('failed',i)
