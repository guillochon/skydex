import requests,csv,io
from concurrent.futures import ThreadPoolExecutor as X
C='&POS=310.4079,-61.3137&INTERSECT=CENTER&ct=csv'
J={'neo':'https://irsa.ipac.caltech.edu/ibe/search/wise/neowiser/p1bm_frm?','aws':'https://irsa.ipac.caltech.edu/ibe/search/wise/allsky/4band_p1bm_frm?'}
def f(k):
    r=requests.get(J[k]+C[1:]+'&columns=scan_id,frame_num,band,mjd_obs,qual_frame,qi_fact,saa_sep,moon_sep,magzp',timeout=90)
    open(f'wl_{k}.csv','w').write(r.text);return k,r.status_code,r.text.count('\n'),r.text[:400]
with X(2) as p:
    for o in p.map(f,J):print(o)
