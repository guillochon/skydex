"""Phase of maximum in short segments, relative to the ZTF-only quadratic ephemeris."""
import numpy as np,pandas as pd,json
from tim import *
from ps1t import ps1
S=np.load('scale.npy',allow_pickle=True).item()
B={k:v for k,v in load().items() if not k.startswith('PS1')};
P1=ps1('tai')
REF=lambda t:289.6310087*t+.5*.7473e-6*t*t
def seg(bs,a,b,S,df=0):
    """bs dict; amplitude common, own mean per band in the segment. returns n,tmean,A,phase,err,dchi2,chi2red"""
    G=np.zeros((2,2));v=np.zeros(2);n=0;tm=[];wm=[];c0=0
    for k,q in bs.items():
        m=(q[0]>=a)&(q[0]<b)
        if m.sum()<2: continue
        t,y,e=q[0][m],q[1][m],q[2][m]*np.sqrt(S.get(k,1));w=e**-2.;ph=2*np.pi*(REF(t)%1);X=np.array([np.cos(ph),np.sin(ph)]);X=X-(X@w/w.sum())[:,None];y=y-w@y/w.sum()
        G+=(X*w)@X.T;v+=(X*w)@y;n+=m.sum();tm+=list(t);wm+=list(w);c0+=(w*y*y).sum()
    if n==0: return None
    c=np.linalg.solve(G,v);A=np.hypot(*c);r=(c0-v@c)/max(1,n-4);C=np.linalg.inv(G)*max(1,r);u=np.array([-c[1],c[0]])/A;return dict(n=int(n),t=float(np.average(tm,weights=wm)),A=float(A),ph=float(np.arctan2(c[1],c[0])/2/np.pi),e=float(np.sqrt(u@C@u)/A/2/np.pi),d=float(v@c),r=float(r),w=(max(tm)-min(tm)))
d=lambda y:(y-2020.4148)*365.25
R=[]
def add(nm,bs,E,S):
    for a,b in E:
        r=seg(bs,d(a),d(b),S)
        if r: r['s']=nm;R.append(r)
if __name__=='__main__':
    add('PS1',P1,[(2009,2010),(2010,2011),(2011,2012),(2012,2013),(2013,2014)],{})
    add('Gaia',{'G':B['Gaia G']},[(2014.6,2015.2),(2015.2,2016.6),(2016.6,2017.5),(2017.5,2018.3),(2018.3,2018.75),(2018.75,2019.3),(2019.3,2020.5)],{})
    add('ATLAS',{k:B[k] for k in B if 'ATLAS' in k},[(2015,2016),(2016,2017),(2017,2018)]+[(y,y+1) for y in range(2018,2027)],S)
    add('ZTF',{k:B[k] for k in B if 'ZTF' in k},[(y,y+1) for y in range(2018,2026)],S)
    D=pd.DataFrame(R);D['yr']=2020.4148+D.t/365.25;D.to_csv('oc.csv',index=False);print(D.round(3).to_string())
