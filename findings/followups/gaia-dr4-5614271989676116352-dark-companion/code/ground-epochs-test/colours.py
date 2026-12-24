import requests,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
from tie import g,TID,RA0,DE0,cd
q=lambda c,cols,rd=.075:requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=[('-source',c),('-c',f'{RA0} {DE0:+}'),('-c.rd',rd),('-out.max','100000')]+[('-out',k) for k in cols.split(',')],timeout=55).text
def rd(t):
    L=[x for x in t.splitlines() if x and x[0]!='#'];return pd.DataFrame([x.split('\t') for x in L[3:]],columns=L[0].split('\t')).apply(pd.to_numeric,errors='coerce')
J=[('II/341/vphasp','RAJ2000,DEJ2000,umag,gmag,rmag,imag,Hamag',['umag','gmag','rmag','imag','Hamag']),('II/349/ps1','RAJ2000,DEJ2000,gmag,rmag,imag,zmag,ymag',['gmag','rmag','imag','zmag','ymag']),('II/363/unwise','RAJ2000,DEJ2000,FW1,FW2',['FW1','FW2'])]
with ThreadPoolExecutor(3) as p:R=list(p.map(lambda j:rd(q(j[0],j[1])),J))
from scipy.spatial import cKDTree
xy=lambda a,d:np.column_stack([(a-RA0)*cd*3600,(d-DE0)*3600]);t=g.loc[TID];T=cKDTree(xy(g.ra,g.dec));f=(g.G.between(16.5,18.9))&(abs(g.bp_rp-t.bp_rp)<.25);out=[]
def cmp(lab,mag,idx):
    s=pd.Series(mag,index=idx);s=s[~s.index.duplicated(keep=False)];tv=s.get(TID,np.nan);ix=[i for i in g.index[f] if i in s.index and i!=TID and np.isfinite(s[i])]
    if len(ix)<12:print(lab,'few',len(ix));return
    c=g.G[ix].values-s[ix].values;x=g.bp_rp[ix].values;k=np.ones(len(x),bool)
    for _ in range(3):b=np.polyfit(x[k],c[k],1);r=c-np.polyval(b,x);sd=1.48*np.median(abs(r[k]));k=abs(r)<4*sd
    e=(t.G-tv)-np.polyval(b,t.bp_rp);print(lab,'target %.2f excess %+.3f (positive = brighter than field) sd %.3f = %+.1f sigma n=%d'%(tv,e,sd,e/sd,len(ix)))
for (c,_,cols),D in zip(J,R):
    a=[k for k in D if k.startswith('RA')][0];d=[k for k in D if k.startswith('DE')][0];D=D[np.isfinite(D[a])];r,i=T.query(xy(D[a],D[d]));D=D[r<.7];ix=g.index[i[r<.7]]
    for m in cols:cmp(c+' '+m,(-2.5*np.log10(D[m].where(D[m]>0)) if m[:2]=='FW' else D[m]).values,ix)
import glob
for f_ in glob.glob('meas/eso_VVVX*18155*.csv')+glob.glob('meas/eso_VVVX*18150*.csv')[:2]:
    d=pd.read_csv(f_);cmp(str(d.filt[0])+' '+f_[-15:-4],-2.5*np.log10(d.flux).values,d.source_id)
