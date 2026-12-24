"""Tie each image to nearby Gaia DR4 stars (affine + colour term). Target and control stars get the same treatment (star left out of its own fit)."""
import glob,sys,numpy as np,pandas as pd
from orbit import pfac,RA0,DE0
TID=3600784101453881088;g=pd.read_csv('field.csv').set_index('source_id');cd=np.cos(np.radians(DE0))
def prep(df):
    q=g.loc[df.source_id];t=df.t.values;d=t-2017.5;fa,fd=pfac(t);P=q.parallax.fillna(.4).values;k=1.*(df.source_id.values!=TID)
    return df.assign(dx=(df.ra.values-q.ra.values)*np.cos(np.radians(q.dec.values))*3.6e6-k*(q.pmra.values*d+P*fa),dy=(df.dec.values-q.dec.values)*3.6e6-k*(q.pmdec.values*d+P*fd),G=q.phot_g_mean_mag.values,col=q.bp_rp.fillna(1.5).values,ruwe=q.ruwe.values,sp=np.hypot(q.pmra_error.values,q.pmdec_error.values)*abs(d)/1.41,X=(q.ra.values-RA0)*cd*60,Y=(q.dec.values-DE0)*60).dropna(subset=['dx','dy']).reset_index(drop=True)
def tie(e,stars,rad=8.,sys=4.,scl=4.):
    ids=e.source_id.values;R=((e.ruwe<1.3)&e.G.between(15,20.3)).values&(ids!=TID);s=np.sqrt((e.ex**2+e.ey**2)/2+e.sp**2+sys**2).values;D=e[['dx','dy']].values;o=[]
    for st in stars:
        j=np.flatnonzero(ids==st)
        if not len(j):continue
        j=j[0];X,Y=e.X.values-e.X[j],e.Y.values-e.Y[j];r=np.hypot(X,Y);A=np.column_stack([np.ones(len(e)),X,Y,e.col.values-e.col[j]]);b=R&(r<rad)&(r>0);m=b;W=np.exp(-.25*(r/scl)**2)/s
        for _ in range(8):
            c=np.linalg.lstsq(A[m]*W[m,None],D[m]*W[m,None],rcond=None)[0];z=D-A@c;q=np.hypot(*z.T)/s/1.18;f=max(np.median(q[m]),.7);m2=b&(q<3.5*f)
            if (m2==m).all():break
            m=m2
        if m.sum()<10:continue
        C=np.linalg.inv((A[m]/s[m,None]).T@(A[m]/s[m,None]));o.append((st,z[j,0],z[j,1],np.sqrt(C[0,0])*f,e.ex[j],e.G[j],e.col[j],m.sum(),f))
    return o
def controls():
    r=np.hypot((g.ra-RA0)*cd,g.dec-DE0)*60;return list(g[(r<7)&g.phot_g_mean_mag.between(18.2,20.1)&(g.ruwe<1.2)&g.pmra.notna()].index)
mad=lambda v:1.48*np.median(abs(v-np.median(v)))
if __name__=='__main__':
    C=controls();R=[]
    for f in sorted(glob.glob('meas/*.csv')):
        d=pd.read_csv(f)
        if len(d)<20 or TID not in d.source_id.values:print('skip',f,len(d));continue
        for z in tie(prep(d),[TID]+C):R.append((d.img[0],d.t[0])+z)
    R=pd.DataFrame(R,columns='img t star x y et ex G col n f'.split());R.to_csv('tied.csv',index=False)
    for i,q in R.groupby('img'):
        c=q[q.star!=TID];c=c[c.G.between(18.8,19.9)];T=q[q.star==TID]
        if not len(T):continue
        T=T.iloc[0];print(f'{i[:34]:35s}{T.t:9.3f}  x {T.x:8.1f} y {T.y:7.1f}  tie {T.et:4.1f} phot {T.ex:4.1f} | ctl n{len(c):3d} med {c.x.median():5.1f} {c.y.median():5.1f} mad {mad(c.x):5.1f} {mad(c.y):5.1f}  nref {T.n:.0f} f {T.f:.1f}')
