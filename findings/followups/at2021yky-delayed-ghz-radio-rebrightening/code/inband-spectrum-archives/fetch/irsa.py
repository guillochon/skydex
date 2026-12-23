import requests,sys
from concurrent.futures import ThreadPoolExecutor as X
Q="where contains(point('ICRS',ra,dec),circle('ICRS',16.959277,27.314787,%s))=1"
C="mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1flux,w1sigflux,w2flux,w2sigflux,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags,nb,na"
T='https://irsa.ipac.caltech.edu/TAP/sync'
J=[('ztf/yky.csv','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',dict(POS='CIRCLE 16.959277 27.314787 0.0004',FORMAT='csv',BAD_CATFLAGS_MASK=32768)),
('raw/neowise.csv',T,dict(QUERY=f'select {C} from neowiser_p1bs_psd '+Q%'0.001',FORMAT='csv')),
('raw/neowise_field.csv',T,dict(QUERY=f'select {C} from neowiser_p1bs_psd '+Q%'0.06',FORMAT='csv')),
('raw/allwise.csv',T,dict(QUERY='select * from allwise_p3as_mep '+Q%'0.001',FORMAT='csv'))]
def f(a):
    n,u,p=a
    try:
        r=requests.get(u,params=p,timeout=400);open(n,'w',encoding='utf8').write(r.text);return n,r.status_code,r.text.count('\n'),r.text[:120]
    except Exception as e:return n,repr(e)[:200]
with X(4) as p:
    for o in p.map(f,J):print(o,flush=True)
