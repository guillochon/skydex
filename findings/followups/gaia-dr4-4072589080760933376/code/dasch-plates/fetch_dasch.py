"""Fetch DASCH DR7 photometry for Gaia DR4 4072589080760933376 and nearby comparison stars.

Usage: python fetch_dasch.py <daschlab-session-dir> <output-csv>

The target is the APASS reference-catalogue star at the Gaia DR3 position. Comparison stars are
APASS stars within 12 arcmin with similar catalogue magnitude (B within 0.3 mag of the target) and
colour (within 0.4 mag), and at least 150 DASCH detections. Writes <output-csv> and a star table
next to it (dasch_stars.csv). Target rows are kept from every plate with a local limiting magnitude of
15.5 or deeper (the target is B = 15.2), detected or not. Comparison rows are kept only if detected on
a plate reaching 15.9 mag, the cut used by dasch_eclipses.py.
Needs daschlab (tested with 1.1.0). DASCH images are not downloaded.
"""
import sys
import numpy as np
import daschlab
from astropy.coordinates import SkyCoord

RA, DEC = 280.903037, -27.067505          # Gaia DR3 4072589080760933376 (epoch 2016)
LIM_KEEP = 15.5

def col(t, name, fill=np.nan, dtype=float):
    c = t[name]
    if hasattr(c, 'filled'):
        c = c.filled(fill)
    return np.asarray(c, dtype=dtype)

def main(sessdir, out):
    sess = daschlab.open_session(sessdir)
    sess.select_target(coords=SkyCoord(RA, DEC, unit='deg'))
    sess.select_refcat('apass')
    rc = sess.refcat()
    c0 = SkyCoord(RA, DEC, unit='deg')
    sep = rc['pos'].separation(c0).arcmin
    tgt = 0
    assert sep[tgt] * 60 < 1.0, 'nearest refcat star is not at the target position'
    m0, col0 = float(rc['stdmag'][tgt]), float(rc['color'][tgt])
    stdmag = col(rc, 'stdmag'); color = col(rc, 'color'); nmatch = col(rc, 'num_matches', 0, int)
    comp = np.where((sep > 0.5) & (sep < 12) & (np.abs(stdmag - m0) < 0.3) &
                    (np.abs(color - col0) < 0.4) & (nmatch >= 150))[0]
    ids = [tgt] + list(comp)
    rows = []
    ntot, limmed = {}, {}
    for i in ids:
        lc = sess.lightcurve(int(i))
        lim = col(lc, 'limiting_mag_local')
        keep = lim >= LIM_KEEP
        ntot[i], limmed[i] = len(lc), float(np.nanmedian(lim))
        mag = col(lc, 'magcal_magdep'); rms = col(lc, 'magcal_magdep_rms')
        af = col(lc, 'aflags', 0, np.int64); bf = col(lc, 'bflags', 0, np.int64)
        tacc = col(lc, 'time_accuracy')
        hjd = np.asarray(lc['time'].jd, float)
        ser = np.asarray(lc['series']).astype(str)
        pn = col(lc, 'platenum', 0, int); mos = col(lc, 'mosnum', 0, int)
        sol = col(lc, 'solnum', 0, int); exn = col(lc, 'expnum', 0, int)
        for k in np.where(keep)[0]:
            rows.append((int(i), str(rc['ref_text'][i]), m0 if i == tgt else stdmag[i],
                         col0 if i == tgt else color[i], sep[i], f'{ser[k]}{pn[k]}_{mos[k]}_{sol[k]}_{exn[k]}',
                         ser[k], hjd[k], tacc[k], mag[k], rms[k], lim[k], af[k], bf[k]))
        print(i, rc['ref_text'][i], int(keep.sum()), flush=True)
    # Star table, then the photometry. Comparison-star rows are kept only when they can enter the
    # analysis (detected, limit >= 15.9 mag); every target row from a plate reaching 15.5 mag is kept.
    with open(out.replace('photometry', 'stars'), 'w', newline='\n') as f:
        f.write('local_id,ref_text,apass_b,apass_bv,sep_arcmin,n_dasch_rows,median_limit_all_rows\n')
        for i in ids:
            f.write(f"{i},{rc['ref_text'][i]},{stdmag[i]:.2f},{color[i]:.2f},{sep[i]:.3f},"
                    f"{ntot[i]},{limmed[i]:.2f}\n")
    rows = [r for r in rows if r[0] == tgt or (np.isfinite(r[9]) and r[11] >= 15.9)]
    with open(out, 'w', newline='\n') as f:
        f.write('local_id,exposure,series,hjd_utc,time_acc_d,magcal_magdep,magcal_magdep_rms,'
                'limiting_mag_local,aflags\n')
        for r in rows:
            f.write(f'{r[0]},{r[5]},{r[6]},{r[7]:.5f},{r[8]:.4f},{r[9]:.3f},{r[10]:.3f},{r[11]:.2f},{r[12]}\n')
    print('rows', len(rows), 'stars', len(ids))

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
