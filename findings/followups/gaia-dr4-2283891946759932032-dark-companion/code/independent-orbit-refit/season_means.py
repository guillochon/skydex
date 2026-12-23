import sys
import numpy as np,pandas as pd,glob
from tie_ground import g,tgt,RA0,DE0,zen
P=pd.read_csv('tied_ps1.csv').assign(sv='ps1');Z=pd.concat([pd.read_csv(f'tied_ztf{b}.csv') for b in range(3)]).assign(sv='ztf')
A=pd.concat([P,Z],ignore_index=True);A['band']=A.band.astype(str)
def normal(q,sv):
    """clip, refraction per band (linear, about the band mean zenith vector) + yearly bins with common offset-free"""
    out=[];q=q.copy();q=q[np.hypot(q.x-q.x.median(),q.y-q.y.median())<4*1.48*np.median(np.hypot(q.x-q.x.median(),q.y-q.y.median()))/1.2]
    q['yr']=np.floor(q.t-.15).astype(int);yrs=sorted(q.yr.unique());bs=sorted(q.band.unique())
    # simultaneous: season means + band offsets + band refraction coefficient (applies to both axes) 
    n=len(q);cols=[];
    for ax in(0,1):
        for y in yrs:
            v=np.zeros(2*n);v[ax*n:(ax+1)*n]=q.yr==y;cols.append(v)
    for ax in(0,1):
        for b in bs[1:]:
            v=np.zeros(2*n);v[ax*n:(ax+1)*n]=q.band==b;cols.append(v)
    for b in bs:cols.append(np.r_[(q.band==b)*q.zx,(q.band==b)*(q.zy)])
    M=np.column_stack(cols);Y=np.r_[q.x,q.y];s=np.r_[q.s,q.s];r0=1/np.array([1e4]*(2*len(yrs))+[15.]*(2*(len(bs)-1))+[40.]*len(bs))
    f=1
    for _ in range(3):
        H=(M/s[:,None]**2/f**2).T@M+np.diag(r0**2);C=np.linalg.inv(H);b=C@((M/s[:,None]**2/f**2).T@Y);r=(Y-M@b)/s;f=np.sqrt((r*r).mean())
    k=len(yrs);return [(sv,yrs[i],q.t[q.yr==yrs[i]].mean(),b[i],b[k+i],C[i,i]**.5,C[k+i,k+i]**.5,(q.yr==yrs[i]).sum()) for i in range(k) if (q.yr==yrs[i]).sum()>=4],f
rows=[]
for st in A.star.unique():
    for sv in('ps1','ztf'):
        q=A[(A.star==st)&(A.sv==sv)&A[['x','y']].notna().all(axis=1)]
        if len(q)<20:continue
        o,f=normal(q,sv);rows+=[(st,f)+r for r in o]
R=pd.DataFrame(rows,columns='star f sv yr t x y ex ey n'.split());R.to_csv('season.csv',index=False)
if __name__=='__main__':
    print(R[R.star==tgt].round(1).to_string())
    for sv in('ps1','ztf'):
        for ax in 'xy':
            c=[];e=[]
            for st,q in R[(R.sv==sv)&(R.star!=tgt)].groupby('star'):
                if len(q)<4:continue
                w=1/q['e'+ax]**2;M=np.column_stack([np.ones(len(q)),q.t-q.t.mean()]);b=np.linalg.lstsq(M*np.sqrt(w.values)[:,None],q[ax]*np.sqrt(w),rcond=None)[0];z=(q[ax]-M@b)*np.sqrt(len(q)/(len(q)-2));c+=list(z);e+=list(q['e'+ax])
            c,e=np.array(c),np.array(e);print(sv,ax,'controls: rms season',c.std().round(1),'median formal',np.median(e).round(1),'excess',np.sqrt(max(0,np.median(c**2)/.455-np.median(e)**2)).round(1))
