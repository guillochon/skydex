import pandas as pd,numpy as np,os
def load(f):
    d=pd.read_csv(f,sep=r'\s+');d=d.rename(columns={d.columns[0]:'MJD'});return d[(d.duJy>0)&(d.duJy<60)&(d['chi/N']<8)&(d.err==0)]
def bins(d,w):
    d=d.copy();d['b']=(d.MJD//w).astype(int);o=[]
    for (F,b),g in d.groupby(['F','b']):
        if len(g)<6:continue
        q=g[abs(g.uJy-g.uJy.median())<4*g.duJy];wt=q.duJy**-2.;o.append((F,g.MJD.mean(),(q.uJy*wt).sum()/wt.sum(),max(wt.sum()**-.5,q.uJy.std()/np.sqrt(len(q))),len(q)))
    return pd.DataFrame(o,columns='F mjd f e n'.split())
if __name__=='__main__':
  for n in('J0006','J0738','J2202','J1346','J0847','J1526','b0006','b0738','b2202','b1346','b0847','b1526'):
    if not os.path.exists(f'atlas/{n}.txt'):continue
    d=load(f'atlas/{n}.txt');s=bins(d,90);print('==',n,len(d))
    for F in 'oc':
        q=s[s.F==F];print(F,'chi2/dof about median %.1f'%(((q.f-q.f.median())**2/q.e**2).mean()),' '.join('%.2f:%.0f±%.0f'%((r.mjd-51544.5)/365.25+2000,r.f,r.e) for r in q.itertuples()))
