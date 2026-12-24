import pandas as pd,numpy as np
d=pd.read_csv('raw/neowise_field.csv');d=d[(d.qi_fact>=1)&(d.saa_sep>=5)];c=np.cos(np.radians(18.2158))
s=d[(d.w1mpro>13)&(d.w1mpro<16.1)].copy();d['kx']=0
s['kx']=(s.ra*c*900).round();s['ky']=(s.dec*900).round();g=s.groupby(['kx','ky']).agg(ra=('ra','median'),dec=('dec','median'),n=('ra','size'));g=g[g.n>80]
P=[(359.7394,18.2158)]+[tuple(x) for x in g[['ra','dec']].values]
for b in('w1','w2'):
  T=[]
  for i,(ra,de) in enumerate(P):
    q=d[np.hypot((d.ra-ra)*c,d.dec-de)*3600<4];q=q[q[b+'flux'].notna()];ep=np.floor(q.mjd/90);m=q.groupby(ep)[b+'flux'].median();m.name=i;T.append(m)
  T=pd.concat(T,axis=1);R=T/T.median();br=[i for i in range(1,len(P)) if 1.0*T[0].median()<T[i].median()];zp=R[br].median(axis=1);R=R.div(zp,axis=0)
  sm=[i for i in range(1,len(P)) if .6*T[0].median()<T[i].median()<1.8*T[0].median()];print(b,'comp',len(br),'similar',len(sm))
  sd=1.4826*(R[sm].sub(R[sm].median(axis=1),axis=0)).abs().median(axis=1)
  print(pd.DataFrame(dict(yr=(R.index*90+45-51544.5)/365.25+2000,zp=zp.values,target=R[0].values,sd=sd.values)).round(3).to_string(index=False))
q=d[np.hypot((d.ra-359.7394)*c,d.dec-18.2158)*3600<4];print(q[q.mjd>60450][['mjd','ra','dec','w1flux','w1sigflux','w2flux','w2sigflux','cc_flags','qual_frame','moon_masked','nb']].to_string())
