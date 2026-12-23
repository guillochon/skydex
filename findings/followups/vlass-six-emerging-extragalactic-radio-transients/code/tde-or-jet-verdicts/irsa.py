import requests
from concurrent.futures import ThreadPoolExecutor as X
from targets import T
C="mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1flux,w1sigflux,w2flux,w2sigflux,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags,nb,na"
U='https://irsa.ipac.caltech.edu/TAP/sync'
J=[]
for n,(r,d) in T.items():
    Q=f"where contains(point('ICRS',ra,dec),circle('ICRS',{r},{d},%s))=1"
    J+=[(f'wise/{n}_field.csv',U,dict(QUERY=f'select {C} from neowiser_p1bs_psd '+Q%'0.12',FORMAT='csv')),
        (f'wise/{n}_mep.csv',U,dict(QUERY='select * from allwise_p3as_mep '+Q%'0.12',FORMAT='csv')),
        (f'wise/{n}_allwise.csv',U,dict(QUERY='select * from allwise_p3as_psd '+Q%'0.003',FORMAT='csv')),
        (f'ztf/{n}.csv','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',dict(POS=f'CIRCLE {r} {d} 0.0006',FORMAT='csv',BAD_CATFLAGS_MASK=32768))]
def f(a):
    n,u,p=a
    try:
        r=requests.get(u,params=p,timeout=500);open(n,'w',encoding='utf8').write(r.text);return n,r.status_code,r.text.count('\n'),r.text[:60]
    except Exception as e:return n,repr(e)[:200]
with X(8) as p:
    for o in p.map(f,J):print(o,flush=True)
