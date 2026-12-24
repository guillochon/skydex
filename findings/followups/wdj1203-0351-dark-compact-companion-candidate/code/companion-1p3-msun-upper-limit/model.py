"""Compare local image-distortion models using the control stars only (target not used)."""
import glob,numpy as np,pandas as pd,sys
from tie import *
def fitstar(e,j,deg,rad,scl,sys_=4.,krig=False):
    ids=e.source_id.values;R=((e.ruwe<1.3)&e.G.between(15,20.4)).values&(ids!=TID);R[j]=False;s=np.sqrt((e.ex**2+e.ey**2)/2+e.sp**2+sys_**2).values;D=e[['dx','dy']].values
    X,Y=e.X.values-e.X[j],e.Y.values-e.Y[j];r=np.hypot(X,Y);c=[X**a*Y**b for a in range(deg+1) for b in range(deg+1-a)];A=np.column_stack(c+[e.col.values-e.col[j]]);b=R&(r<rad);m=b;W=np.exp(-.25*(r/scl)**2)/s
    for _ in range(8):
        if m.sum()<A.shape[1]+6:return None
        k=np.linalg.lstsq(A[m]*W[m,None],D[m]*W[m,None],rcond=None)[0];z=D-A@k;q=np.hypot(*z.T)/s/1.18;f=max(np.median(q[m]),.7);m2=b&(q<3.5*f)
        if (m2==m).all():break
        m=m2
    return z[j,0],z[j,1],m.sum(),f
OPT={'aff8':(1,8,4),'aff4':(1,4.5,2),'aff3':(1,3.5,1.5),'quad8':(2,8,4),'quad6':(2,6,2.5),'cub9':(3,9,5),'cub13':(3,13,6),'quad13':(2,13,6),'aff13':(1,13,7),'quart':(4,13,8)}
if __name__=='__main__':
    C=controls()
    for f in sorted(glob.glob('meas/*.csv')):
        d=pd.read_csv(f);
        if TID not in d.source_id.values or len(d)<30 or '_u_' in f:continue
        e=prep(d);ids=list(e.source_id);J=[ids.index(s) for s in C if s in ids];J=[j for j in J if 18.5<e.G[j]<20];jt=ids.index(TID);L=[]
        for k,o in OPT.items():
            z=[fitstar(e,j,*o) for j in J];z=np.array([(a[0],a[1]) for a in z if a]);T=fitstar(e,jt,*o)
            if len(z)<6 or T is None:continue
            L.append(f'{k}:{len(z)} {np.hypot(mad(z[:,0]),mad(z[:,1]))/1.414:.1f} T({T[0]:.0f},{T[1]:.0f})')
        print(f[5:32],'%.2f'%e.t[0],' | '.join(L))
