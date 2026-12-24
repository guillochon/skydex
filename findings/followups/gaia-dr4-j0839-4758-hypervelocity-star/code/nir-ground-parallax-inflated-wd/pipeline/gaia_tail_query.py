# split into random_index/area slices so each query is short
import time
from g import tap
from concurrent.futures import ThreadPoolExecutor
col="source_id,l,b,parallax,parallax_error,pm,phot_g_mean_mag,bp_rp,ruwe,visibility_periods_used,astrometric_excess_noise,ipd_frac_multi_peak"
J={'q_near.csv':"select %s from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(129.96091,-47.974965,0.7)) and phot_g_mean_mag between 19.8 and 20.4"%col}
N=1811709771
N8=2**59
# healpix level-0 slices of source_id, 12 pieces each split in 4
for h in range(48):
    J['fast_%02d.csv'%h]="select %s from gaiadr4.gaia_source where source_id between %d and %d and pm>150 and phot_g_mean_mag between 19.3 and 20.6 and ruwe<1.1"%(col,h*N8//4,(h+1)*N8//4-1)
def r(f):
    for n in range(8):
        try:
            tap(J[f],f)
            if open(f,encoding='utf8').read(9)=='source_id':return f,'ok'
        except Exception as e:pass
        time.sleep(15)
    return f,'fail'
if __name__=='__main__':
    with ThreadPoolExecutor(3) as p:print([x for x in p.map(r,J) if x[1]!='ok'])
