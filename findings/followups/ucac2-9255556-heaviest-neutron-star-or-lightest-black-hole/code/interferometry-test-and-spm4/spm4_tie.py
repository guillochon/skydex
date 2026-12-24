"""Step 2. Tie SPM4 locally to Gaia DR4. SPM4 positions (given at epoch 2000) and proper motions are turned back into two positions,
1974.2 (first plates) and 2006.4 (CCDs), minus the Gaia straight line. Error = leave-one-out scatter of stars like the target."""
import json,numpy as np,pandas as pd
from scipy.spatial import cKDTree
RA,DE=185.436370,-52.343030;TID=6077537779376095104;T1,T2=1974.2,2006.4;mad=lambda v:1.4826*np.nanmedian(abs(v-np.nanmedian(v)))
L=[l.rstrip('\n').split('\t') for l in open('spm4.tsv',encoding='utf8') if l.strip() and l[0]!='#'];S=pd.DataFrame(L[3:],columns=L[0])
for c in S.columns[1:]:S[c]=pd.to_numeric(S[c],errors='coerce')
S=S[S.Vmag<15.5].reset_index(drop=True);g=pd.read_csv('gaia4.csv');c=np.cos(np.radians(g.dec))
g['r0']=g.ra-17.5*g.pmra/3.6e6/c;g['d0']=g.dec-17.5*g.pmdec/3.6e6;g=g[np.isfinite(g.r0)].reset_index(drop=True)
xy=lambda r,d:np.c_[(np.asarray(r)-RA)*np.cos(np.radians(np.asarray(d)))*3600,(np.asarray(d)-DE)*3600]
d,i=cKDTree(xy(S.RAJ2000,S.DEJ2000)).query(xy(g.r0,g.d0),distance_upper_bound=1.);k=np.isfinite(d)
m=pd.concat([g[k].reset_index(drop=True),S.iloc[i[k]].reset_index(drop=True)],axis=1);c=np.cos(np.radians(m.dec))
x=(m.RAJ2000-m.r0)*c*3.6e6;y=(m.DEJ2000-m.d0)*3.6e6
for n,t in(('1974',T1),('2006',T2)):m['x'+n]=x+(t-2000)*(m.pmRA-m.pmra);m['y'+n]=y+(t-2000)*(m.pmDE-m.pmdec)
V=['x1974','y1974','x2006','y2006'];m['u']=(m.ra-RA)*np.cos(np.radians(DE));m['v']=m.dec-DE;m['sep']=np.hypot(m.u,m.v)
m=m[(m.phot_g_mean_mag>10.5)&(m.e_pmRA<4)&(m.e_RAJ2000<40)];ref=m[(m.ruwe<1.3)&(m.source_id!=TID)]
like=ref[ref.phot_g_mean_mag.between(11.2,12.6)&ref.bp_rp.between(1.1,1.9)&(ref.sep<1.1)&(ref.Nc>=2)&(ref.e_pmRA<1.3)]
R=[];sc=np.r_[m[m.source_id==TID].index,like.index]
for j in sc:
    s=m.loc[j];r=np.hypot(ref.u-s.u,ref.v-s.v).values;k=(r<.3)&(ref.index.values!=j);q=ref[V].values[k];w=np.exp(-.25*(r[k]/.15)**2)[:,None]
    A=np.c_[np.ones(k.sum()),ref.u[k]-s.u,ref.v[k]-s.v,ref.phot_g_mean_mag[k]-s.phot_g_mean_mag];ok=np.ones(len(q),bool)
    for it in range(3):
        p=np.linalg.lstsq(A[ok]*w[ok],q[ok]*w[ok],rcond=None)[0];z=q-A@p;ok=(abs(z)<3.5*np.array([mad(a) for a in z[ok].T])).all(1)
    R.append(s[V].values.astype(float)-p[0])
R=np.array(R);sd=[z[abs(z)<4*mad(z)].std() for z in R[1:].T];print(len(like),'controls; target',R[0].round(1),'+-',np.round(sd,1),'percentile of |offset| in controls',[round(float((abs(R[1:,a])<abs(R[0,a])).mean()),2) for a in range(4)])
json.dump(dict(first=R[0][:2].tolist(),last=R[0][2:].tolist(),e_first=sd[:2],e_last=sd[2:]),open('spm4_tie.json','w'))
o=m.loc[sc,['source_id','ra','dec','phot_g_mean_mag','bp_rp','ruwe']].copy();o[V]=R.round(1);o.round(5).to_csv('spm4_controls.csv',index=False)
