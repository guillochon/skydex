import numpy as np,pandas as pd
def load(f):
    d=pd.read_csv(f,sep=r'\s+');d=d.rename(columns={d.columns[0]:'MJD'});n=len(d)
    d=d[(d.duJy>0)&(d.duJy<60)&(d['chi/N']<8)&(d.err==0)&(d.Sky>17.5)] if 'Sky' in d else d
    return d,n
def nights(d):
    d=d.copy();d['n']=np.floor(d.MJD);o=[]
    for (n,F),g in d.groupby(['n','F']):
        w=g.duJy**-2.;m=(g.uJy*w).sum()/w.sum();o.append((g.MJD.mean(),F,m,max(w.sum()**-.5,g.uJy.std()/np.sqrt(len(g)) if len(g)>1 else 0)))
    return pd.DataFrame(o,columns='mjd F f e'.split())
if __name__=='__main__':
  A={}
  for s in('yky','blank1'):
    d,n=load(f'atlas/{s}.txt');q=nights(d);A[s]=q;print(s,n,len(d),q.mjd.min(),q.mjd.max())
    for F in'co':
        x=q[q.F==F].copy();x['s']=((x.mjd-57200)//365.25).astype(int);pre=x[(x.mjd<59440)];
        # season means with empirical error
        r=[]
        for k,g in x[(x.mjd<59440)|(x.mjd>59750)].groupby('s'):
            m=np.median(g.f);sc=1.4826*np.median(abs(g.f-m));r.append((k,round(g.mjd.mean()),len(g),round(float(m),1),round(1.2533*sc/np.sqrt(len(g)),1)))
        print(s,F,'seasons (id,mjd,nights,median uJy,err)',r)
        # 20-d bins outside flare
        x['b']=(x.mjd//20).astype(int);b=x[(x.mjd<59440)|(x.mjd>59750)].groupby('b').agg(m=('f','median'),n=('f','size'),t=('mjd','mean'));b=b[b.n>=4];md=b.m.median();sd=1.4826*(b.m-md).abs().median();print('   20d bins',len(b),'sd %.1f'%sd,'top',[(round(t),round(m-md,1)) for t,m in b.sort_values('m',ascending=False)[['t','m']].values[:4]])
        fl=x[(x.mjd>59460)&(x.mjd<59520)];print('   peak',fl.f.max() if len(fl) else None)
  a=A['yky'];a.to_csv('raw/atlas_nights.csv',index=False)
  # difference between target and blank position, relative to 2016-08..2021-08 seasons
  for F in'co':
      y,b=A['yky'],A['blank1'];y=y[y.F==F].assign(n=np.floor(y.mjd));b=b[b.F==F].assign(n=np.floor(b.mjd));m=y.merge(b,on='n',suffixes=('','b'));m['d']=m.f-m.fb;m['s']=((m.mjd-57200)//365.25).astype(int)
      base=m[(m.mjd>57565)&(m.mjd<59440)];md=np.median(base.d);se=lambda v:1.2533*1.4826*np.median(abs(v-np.median(v)))/np.sqrt(len(v))
      print(F,'baseline',round(md,1),'+-',round(se(base.d),1),'seasons minus baseline:',[(k,round(g.mjd.mean()),len(g),round(np.median(g.d)-md,1),round(np.hypot(se(g.d),se(base.d)),1)) for k,g in m[(m.mjd<59440)|(m.mjd>59750)].groupby('s')])
