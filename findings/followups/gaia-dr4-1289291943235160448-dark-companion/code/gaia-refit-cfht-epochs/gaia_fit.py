import sys,numpy as np;from orbit_model import *;import sampler as S
raw=load('epoch_astrometry_raw.csv');raw['w']+=.0537*raw['pf'];raw=raw[raw['s']<3]
if __name__=='__main__':
    print(len(raw),raw['t'].min(),raw['t'].max(),'err med',np.median(raw['s']))
    G=gaia_data(raw)
    def l1(D,extra=None):
        X=np.column_stack([D.L,D.pf]+([] if extra is None else [extra]));b=np.linalg.lstsq(X/D.sig[:,None],D.y/D.sig,rcond=None)[0];z=(D.y-X@b)/D.sig;return (z*z).sum(),z
    print('single',l1(G)[0]);
    for n in(2,3,4,5):print('poly',n,l1(G,np.column_stack([v for k in range(2,n+1) for v in(G.ce*G.t**k,G.cn*G.t**k)]))[0])
    d=np.genfromtxt('../../../../code/gaia-dr4-1289291943235160448-dark-companion/gaia_transits.csv',delimiter=',',names=True);print('their',len(d));
    import pandas as pd;m=pd.merge_asof(pd.DataFrame(raw).sort_values('t'),pd.DataFrame(d).sort_values('t_jyear'),left_on='t',right_on='t_jyear',direction='nearest',tolerance=2e-4);q=m.dropna(subset=['w_mas']);print('match',len(q),'w diff sd',(q.w-q.w_mas).std(),'sig ratio',(q.s/q.sig_mas).median())
    for sd in(1,2):
        s,l,a=S.run(G,seed=sd,N=60,burn=12000,n=16000);show(f'gaia {sd}',s,l,a);np.savez(f'post_gaia{sd}.npz',s=s,l=l)
