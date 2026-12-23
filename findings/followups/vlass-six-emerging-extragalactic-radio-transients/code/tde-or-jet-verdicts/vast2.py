import pyvo,re,json,numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.table import Table
from concurrent.futures import ThreadPoolExecutor as X
from targets import T
U='https://casda.csiro.au/casda_vo_tools/tap'
r=pyvo.dal.TAPService(U).run_sync("select table_name from tap_schema.tables where table_name like '%vast_extragal%component%'").to_table();N=[str(x['table_name']) for x in r]
want={'J0006':('0000m31','0000m37','0028m31'),'J2202':('2208p06','2143p06','2208p00')};D={}
for n in want:
    c=Table.read(f'cat/{n}_casda.ecsv',format='ascii.ecsv')
    for x in c:
        try:
            t=float(x['t_min'])
            if t>0:D[str(x['obs_id'])]=t
        except Exception:pass
J=[(n,x) for n in want for x in N if any('vast_'+w in x for w in want[n])]
def f(a):
    n,t=a;ra,de=T[n]
    for k in range(3):
        try:
            q=pyvo.dal.TAPService(U).run_sync(f"select ra_deg_cont,dec_deg_cont,flux_peak,flux_peak_err,flux_int,flux_int_err,spectral_index,spectral_index_err,rms_image from {t} where 1=CONTAINS(POINT('ICRS',ra_deg_cont,dec_deg_cont),CIRCLE('ICRS',{ra},{de},0.4))").to_table();break
        except Exception as e:q=str(e)[:100]
    if isinstance(q,str):return n,t,q
    q=np.array([[float(v) for v in x] for x in q]);return n,t,q.tolist()
with X(10) as p:R=list(p.map(f,J))
json.dump(dict(R=R,D=D),open('raw/vast.json','w'))
for n,t,q in R:
    sb=re.search(r'sb(\d+)',t)[1];d=D.get('ASKAP-'+sb,np.nan);fl=re.search('vast_(\d+[mp]\d+)',t)[1]
    if isinstance(q,str) or not q:print(n,fl,sb,'no coverage/err',q if isinstance(q,str) else '');continue
    q=np.array(q);ra,de=T[n];s=np.hypot((q[:,0]-ra)*np.cos(np.radians(de)),q[:,1]-de)*3600;i=s.argmin();rm=np.median(q[s<900,8]) if (s<900).any() else np.nan
    print(n,fl,sb,'%.2f'%((d-51544.5)/365.25+2000),'n',len(q),'rms %.2f'%rm,'DET peak %.2f+-%.2f int %.2f si %.1f+-%.1f sep %.1f'%(*q[i,2:5],q[i,6],q[i,7],s[i]) if s[i]<8 else 'none (nearest %.0f as)'%s[i])
