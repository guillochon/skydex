"""The finding's own ground table, averaged by season, against the Gaia-only prediction (nothing refitted)."""
import pandas as pd;from predict import *
q=pd.read_csv('../../../../code/gaia-dr4-1289291943235160448-dark-companion/ground_positions.csv');z=draws();rows=[]
for (s,y),r in q.groupby(['survey','season']):
    W=1/r.sig_mas**2;m=[(r[c]*W).sum()/W.sum() for c in('t_jyear','x_mas','y_mas')];nb=r.band.nunique()
    e=np.sqrt((1.22 if s=='ztf' else 1.15)**2/W.sum()+(9+9/nb if s=='ztf' else 9+(8**2 if r.season.iloc[0]<=2010 and s=='ps1' else 0)+r.offset_sig_mas.max()**2+r.season_sig_mas.max()**2/nb));rows.append((s,y,len(r),*m,e))
R=pd.DataFrame(rows,columns='sv season n t x y e'.split());T=R.t.values;se,sn,_=single(T);e,n=pred(z,T)
for a,b,c in(('E',se,e),('N',sn,n)):
    v=R.x if a=='E' else R.y;R['line'+a]=v-b;R['orb'+a]=v-np.median(c,0);R['sd'+a]=c.std(0)
print(R.round(1).to_string())
for nm,m in(('ztf',R.sv=='ztf'),('ztf 2020+',(R.sv=='ztf')&(R.season>=2020)),('all',R.sv!='')):
    m=m.values;off=5.
    def chi(dx,dy):   # shared survey offset of 5 mas marginalised per survey
        t=0
        for d in(dx,dy):
            C=np.diag(R.e[m]**2)+off**2*(np.equal.outer(pd.factorize(R.sv)[0][m],pd.factorize(R.sv)[0][m]));t+=d@np.linalg.solve(C,d)
        return t
    cs=chi((R.x-se)[m].values,(R.y-sn)[m].values);co=np.array([chi((R.x-e[i])[m].values,(R.y-n[i])[m].values) for i in range(1000)]);print(nm,2*m.sum(),'values: straight line',round(cs,1),'median orbit',round(chi((R.x-np.median(e,0))[m].values,(R.y-np.median(n,0))[m].values),1),'draws 16/50/84',np.percentile(co,[16,50,84]).round(1))
