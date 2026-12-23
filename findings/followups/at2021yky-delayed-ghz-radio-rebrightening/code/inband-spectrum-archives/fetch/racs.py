import pyvo,warnings,requests;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as X
def f(n):
    t=pyvo.dal.TAPService('https://casda.csiro.au/casda_vo_tools/tap')
    try:
        r=t.run_sync(f"select * from AS110.{n} where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',17.42,27.5,0.9))",maxrec=50000).to_table();r.write(f'raw/{n}.ecsv',overwrite=True,format='ascii.ecsv');return n,len(r)
    except Exception as e:return n,str(e)[:200]
with X(4) as p:
    print(*p.map(f,('racs_low2_v02','racs_mid_components_v01')))
