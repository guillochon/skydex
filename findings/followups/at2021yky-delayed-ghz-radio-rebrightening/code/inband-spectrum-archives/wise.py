import pandas as pd,numpy as np
RA,D=16.959277,27.314787
d=pd.read_csv('raw/neowise_field.csv');a=pd.read_csv('raw/allwise.csv').rename(columns=lambda c:c.replace('_ep',''))
def clean(x):return x[(x.qi_fact>=0.5 if 0 else x.qi_fact>=1)&(x.saa_sep>=5)&(x.moon_masked.astype(str).isin(['0','00','0000']))]
d['r']=np.hypot((d.ra-RA)*np.cos(np.radians(D)),d.dec-D)*3600
c=clean(d).copy();c['ep']=np.floor((c.mjd-56600)/90).astype(int)
def ep(x,b):
    o=[]
    for k,g in x.groupby('ep'):
        f=g[f'{b}flux'].astype(float);e=g[f'{b}sigflux'].astype(float);m=np.isfinite(f)&np.isfinite(e)&(e>0)
        # flux in DN -> use calibrated: per-frame zero point from mpro where available
        f,e=f[m],e[m]
        if len(f)<4:continue
        w=e**-2;mu=(f*w).sum()/w.sum();md=np.median(f);k2=abs(f-md)<4*1.4826*np.median(abs(f-md));mu=(f[k2]*w[k2]).sum()/w[k2].sum();o.append((k,g.mjd.mean(),mu,max(w[k2].sum()**-.5,f[k2].std()/np.sqrt(k2.sum())),k2.sum()))
    return pd.DataFrame(o,columns=['ep','mjd','f','e','n'])
# comparison stars: group field by position
ref=d[(d.w1mpro<14.5)&(d.w1mpro>11)&(d.r>15)].copy();ref['key']=(ref.ra*1800).round().astype(int).astype(str)+'_'+(ref.dec*1800).round().astype(int).astype(str)
ks=ref.key.value_counts();ks=ks[ks>150].index[:60]
for b in('w1','w2'):
    S={}
    for k in ks:
        g=clean(ref[ref.key==k]).copy();g['ep']=np.floor((g.mjd-56600)/90).astype(int);e=ep(g,b);
        if len(e)>15:S[k]=(e.set_index('ep').f/e.f.median())
    M=pd.DataFrame(S);z=M.median(axis=1);sc=(M.div(z,axis=0)).std();print(b,'n comp',M.shape[1],'epoch zp std %.4f'%z.std(),'median comp scatter %.4f'%sc.median())
    t=ep(c[c.r<3],b).set_index('ep');t.f/=z.reindex(t.index);t.e/=z.reindex(t.index)
    t['e2']=np.hypot(t.e,0.01*t.f);pre=t[t.mjd<59440];mu=(pre.f/pre.e2**2).sum()/(1/pre.e2**2).sum()
    t['x']=(t.f-mu)/t.e2;t['frac']=(t.f/mu-1);print('pre mean',mu,'chi2 pre',((pre.f-mu)**2/pre.e2**2).sum(),len(pre));print(t.round(3).to_string())
    t.to_csv(f'raw/wise_{b}.csv')
