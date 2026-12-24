import sys;sys.argv=['x'];sys.path.insert(0,'scripts')
import sn;from sn import *
from concurrent.futures import ProcessPoolExecutor
Z=[.02,.03,.04,.048,.06,.072,.085,.1]
def job(a):
    s,z=a;sn.zs=[z];b=run(s);return s,z,b
if __name__=='__main__':
    S=['salt2','hsiao']+[e for e in extra if 'sdss' not in e and '04d' not in e and '1993j' not in e and '2011fu' not in e and '2008d' not in e and '2006aj' not in e];r={}
    with ProcessPoolExecutor(3) as ex:
        for s,z,b in ex.map(job,[(s,z) for s in S for z in Z],chunksize=8):r.setdefault(s,{})[z]=b
    print('%-20s'%'chi2 (22 dof)',Z)
    rows=[]
    for s in sorted(r,key=lambda s:min(b[0] for b in r[s].values() if not isinstance(b,str))):
        print('%-20s'%s,['%.0f'%r[s][z][0] if not isinstance(r[s][z],str) else '-' for z in Z],r[s][.06][3:]);
        for z in Z:
            b=r[s][z]
            if not isinstance(b,str):rows.append(dict(template=s,z=z,chi2=round(b[0],1),dof=b[1],M_r=b[4],**b[3]))
    pd.DataFrame(rows).to_csv('raw/template_fits.csv',index=False)
