# SPHEREx flux at the SN position and at ring control positions (same distance from the galaxy centre), 2025-26
import sys,glob,numpy as np;sys.path.insert(0,'s')
import spx_phot2 as M
from concurrent.futures import ProcessPoolExecutor
G=(310.4124166,-61.3122103);cd=.4801;r=np.hypot((310.407861-G[0])*cd,-61.313679-G[1]);a0=np.arctan2(-61.313679-G[1],(310.407861-G[0])*cd)
def job(a):
    i,fn=a;an=a0+np.radians(45*i);s=dict(M.S[2]);s['ra']=str(G[0]+r*np.cos(an)/cd);s['dec']=str(G[1]+r*np.sin(an));M.S[2]=s
    q=M.one(fn);return i,q
if __name__=='__main__':
    fs=sorted(glob.glob('cut/*D6_*'));fs+=sorted(glob.glob('cut/*D5_*'))
    assert abs(float(M.S[2]['ra'])-310.40787)<1e-3
    J=[(i,f) for i in range(8) if i not in() for f in fs]
    with ProcessPoolExecutor(3) as p:R=[(i,q) for i,q in p.map(job,J,chunksize=16) if q and 'err' not in q]
    for i in range(8):
        an=a0+np.radians(45*i);dx=(G[0]+r*np.cos(an)/cd-310.4163286)*cd*3600;dy=(G[1]+r*np.sin(an)+61.3108611)*3600
        for lo,hi in((3.8,4.42),(4.42,5.05)):
            q=[x for k,x in R if k==i and lo<x['lam']<hi and x['c2']<3];f=np.array([x['sn'] for x in q]);e=np.array([x['esn']*max(x['c2'],1)**.5 for x in q])
            w=1/e**2;m=(w*f).sum()/w.sum();k=abs(f-m)<3.5*e;w=w[k];m=(w*f[k]).sum()/w.sum();print('pos',i,'from star',round(np.hypot(dx,dy),1),lo,hi,k.sum(),round(m,1),'+-',round(w.sum()**-.5,1),'chi2r',round((((f[k]-m)/e[k])**2).mean(),2))
