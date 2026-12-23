from deb2 import *
import csv
rows=[]
for k in sorted(N):
    L=N[k];f,c,x,n=fit(L,[(0,0),(sepE,sepN)]);e=np.sqrt(np.diag(c)*max(x/n,1));m=np.mean([s['mjd'] for s in L])
    for i,o in enumerate('AB'): rows.append(dict(comp=o,mjd=round(m,4),band='lsst'+k[1],flux=round(f[i],1),err=round(e[i],1),err_adopted=round(float(np.hypot(e[i],75 if k[1]!='r' else 50)),1),n=len(L),rho=round(c[0,1]/np.sqrt(c[0,0]*c[1,1]),2),src='Rubin'))
csv.DictWriter(open('rubin_AB.csv','w',newline=''),rows[0]).writeheader() if 0 else None
w=csv.DictWriter(open('rubin_AB.csv','w',newline=''),rows[0]);w.writeheader();w.writerows(rows)
