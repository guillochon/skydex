import sys
from orbit_model import *
import pandas as pd
from tie_ground import pfac,tgt
def ground_rows(sv,infl=1.0,star=tgt,skip=()):
    R=pd.read_csv('season.csv');R=R[(R.star==star)&R.sv.isin(sv)&~R.yr.isin(skip)];n=len(R);t=np.r_[R.t,R.t]-2017.5;o,z=np.ones(n),np.zeros(n)
    # ground offsets already have the DR4 5-parameter model (pm 1.4668,2.0159 plx .9519) removed: put it back
    pa,pd_=pfac(R.t.values);x=R.x.values+1.46676*(R.t.values-2017.5)+.95188*pa;y=R.y.values+2.01588*(R.t.values-2017.5)+.95188*pd_
    # frame offset of each survey: centre and width from the control stars' weighted means (same reduction)
    A=pd.read_csv('season.csv');wid=[];x=x.copy();y=y.copy()
    for ax,arr in(('x',x),('y',y)):
        for s in sv:
            c=[np.average(q[ax],weights=1/q['e'+ax]**2) for st,q in A[(A.sv==s)&(A.star!=tgt)].groupby('star') if q.n.sum()>=30];arr[(R.sv==s).values]-=np.mean(c);wid.append(np.std(c,ddof=1)*np.sqrt(1+1/len(c)))
            if star==tgt and __name__=='__main__':print(s,ax,'offset',np.mean(c).round(1),'width',round(wid[-1],1),len(c))
    off=[np.r_[(R.sv==s)*1.,z] for s in sv]+[np.r_[z,(R.sv==s)*1.] for s in sv]
    return t,np.r_[o,z],np.r_[z,o],np.r_[pa,pd_],np.r_[x,y],infl*np.r_[R.ex,R.ey],np.column_stack([np.r_[o,z],np.r_[z,o],t*np.r_[o,z],t*np.r_[z,o]]+off),wid
def combo(d,sv,infl=1.0,skip=(),extra=None,ew=()):
    G=gaia_data(d);g=ground_rows(sv,infl,skip=skip);ng=len(g[7]);X=np.zeros((len(d),0)) if extra is None else extra;k=X.shape[1]
    # zeta: Gaia parallax zero point -0.053 handled by shifting data
    L=np.vstack([np.hstack([G.L,np.zeros((len(d),ng)),X]),np.hstack([g[6],np.zeros((len(g[0]),k))])])
    return Data(np.r_[G.t,g[0]],np.r_[G.ce,g[1]],np.r_[G.cn,g[2]],np.r_[G.pf,g[3]],np.r_[G.y,g[4]],np.r_[G.sig,g[5]],L,[100,100,50,50.]+list(g[7])+list(ew),np.r_[G.isg,np.zeros(len(g[0]),bool)])
def theirs(d):
    import json
    q=pd.read_csv('../../../../code/gaia-dr4-2283891946759932032-dark-companion/ground_positions.csv');E=dict(ps1=(1.2,3.5,5.,3.),ztf=(1.,3.5,11.5,2.5));rows=[]
    # their exposures, combined here into season means with their published error model
    for (sv,y),r in q.groupby(['survey','season']):
        k,o,n,s=E[sv];e=k*r.sig_mas;W=1/(e**2);nn=r.night.nunique();er=np.sqrt(1/W.sum()+n*n/nn+s*s)
        rows.append((sv,(r.t_jyear*W).sum()/W.sum(),(r.x_mas*W).sum()/W.sum(),(r.y_mas*W).sum()/W.sum(),er,(r.pa*W).sum()/W.sum(),(r.pd*W).sum()/W.sum(),len(r)))
    R=pd.DataFrame(rows,columns='sv t x y e pa pd n'.split());print(R.round(2).to_string());n=len(R);t=np.r_[R.t,R.t]-2017.5;o,z=np.ones(n),np.zeros(n)
    off=[np.r_[(R.sv==s)*1.,z] for s in('ps1','ztf')]+[np.r_[z,(R.sv==s)*1.] for s in('ps1','ztf')]
    G=gaia_data(d);L=np.vstack([np.hstack([G.L,np.zeros((len(d),4))]),np.column_stack([np.r_[o,z],np.r_[z,o],t*np.r_[o,z],t*np.r_[z,o]]+off)])
    return Data(np.r_[G.t,t],np.r_[G.ce,o,z],np.r_[G.cn,z,o],np.r_[G.pf,R.pa,R.pd],np.r_[G.y,R.x,R.y],np.r_[G.sig,R.e,R.e],L,[100,100,50,50.]+[3.5]*4,np.r_[G.isg,np.zeros(2*n,bool)])
raw=load('epoch_astrometry_raw.csv')
if __name__=='__main__':
    import sampler as fast
    raw['w']+=.0533*raw['pf']                      # Gaia parallax zero point
    which=sys.argv[1] if len(sys.argv)>1 else 'all'
    D={'all':lambda:combo(raw,('ps1','ztf')),'gaia':lambda:gaia_data(raw),'theirs':lambda:theirs(raw)}[which]()
    for seed in (31,32):
        s,l,a=fast.run(D,seed=seed);show(f'{which} seed {seed}',s,l,a);np.savez(f'post_{which}.npz',s=s,l=l)
