from astroquery.mast import Observations
import warnings;warnings.filterwarnings('ignore')
from foot_in import inside,P
from astropy.time import Time
import csv
t=Observations.query_criteria(coordinates="64.0422 -24.0624",radius="0.03 deg",obs_collection="HST",instrument_name="WFC3/IR",t_min=[55000,61700])
rows=[]
for r in t:
    f=str(r['filters']); o=str(r['obs_id'])
    if f=='detection' or o.startswith('hst_') : continue
    cov=''.join(k for k in P if inside(r['s_region'],*P[k]))
    if not cov: continue
    rows.append((Time(float(r['t_min']),format='mjd').iso[:10],f,o,cov,round(float(r['t_exptime'])),str(r['proposal_id']),str(r['dataURL'])))
rows.sort(key=lambda x:(x[1],x[0]))
csv.writer(open('ir_visits.csv','w',newline='')).writerows(rows)
for r in rows:print(*r[:6])
