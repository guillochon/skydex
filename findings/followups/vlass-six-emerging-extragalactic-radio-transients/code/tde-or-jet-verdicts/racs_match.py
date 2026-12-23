from astropy.table import Table;import numpy as np
from targets import T
for n,(r,d) in T.items():
    c=np.cos(np.radians(d))
    for m in('racs_dr1_gaussians_galacticcut_v2021_08_v02','racs_low2_v02','racs_mid_components_v01','racs_high_components_v01','lotss3'):
        try:t=Table.read(f'cat/{n}_{m}.ecsv',format='ascii.ecsv')
        except Exception:continue
        if not len(t):print(n,m,0);continue
        R=[k for k in t.colnames if k.lower() in('ra','raj2000')][0];D=[k for k in t.colnames if k.lower() in('dec','dej2000')][0]
        s=np.hypot((np.array(t[R],float)-r)*c,np.array(t[D],float)-d)*3600;i=np.argsort(s)[:2]
        print(n,m,len(t))
        for j in i:
            if s[j]<60:print('   sep %.1f'%s[j],{k:str(t[k][j])[:12] for k in t.colnames if any(q in k.lower() for q in('flux','peak','date','epoch','scan','noise','sbid','rms','mosaic'))})
