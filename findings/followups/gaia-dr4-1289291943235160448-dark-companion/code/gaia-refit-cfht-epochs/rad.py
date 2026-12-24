"""CFHT ties with an explicit optical distortion: per-star local affine + shared radial cubic (and quintic) about the field centre, E and N solved together."""
import tracks as T,numpy as np,pandas as pd
CEN={'2610276':(223.5949201675,32.942446282),'2610485':(223.963255875,32.29517487608),'2771840':(223.174397433,32.60982931493)}   # field centre of each image
def solve(e,j,cen,rad=14,scl=6,k=1,quad=False,col=False,drop=()):
    X,Y=e.X.values-e.X[j],e.Y.values-e.Y[j];r=np.hypot(X,Y);Xc,Yc=(e.X.values-cen[0])/60,(e.Y.values-cen[1])/60;R2=Xc**2+Yc**2;o,z=np.ones(len(e)),np.zeros(len(e));n=len(e)
    base=[o,X,Y]+([X*X,X*Y,Y*Y] if quad else [])+([e.col.fillna(1.2).values-(e.col[j] if np.isfinite(e.col[j]) else 1.2)] if col else [])
    cols=[np.r_[b,z] for b in base]+[np.r_[z,b] for b in base]+[np.r_[Xc*R2**(q+1)-Xc[j]*R2[j]**(q+1),Yc*R2**(q+1)-Yc[j]*R2[j]**(q+1)]*1e3 for q in range(k)]
    A=np.column_stack(cols);y=np.r_[e.dx,e.dy];s=e.s0.values;ok=e.ok.values&(r<rad)&(r>0)&~np.isin(e.source_id.values,drop);m=ok.copy()
    for _ in range(10):
        W=np.exp(-.25*(r/scl)**2)/s;w=np.r_[W*m,W*m];c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0];q=(y-A@c).reshape(2,-1);rr=np.hypot(*q)/s;f=np.median(rr[m])/1.18;m2=ok&(rr<3.3*max(f,.6))
        if (m2==m).all() or m2.sum()<14:break
        m=m2
    return q[:,j],m.sum(),np.median(np.hypot(*q)[m])/1.18,c[-k:] if k else 0
V=dict(k1=dict(),k2=dict(k=2),k1_wide=dict(scl=20),k2_wide=dict(k=2,scl=20),k1_near=dict(rad=9,scl=3.5),k1_quad=dict(quad=True,scl=20),quad=dict(quad=True,k=0,scl=6),k1_col=dict(col=True,scl=20))
if __name__=='__main__':
    for o in('2610276','2610485','2771840'):
        cen=((CEN[o][0]-T.RA0)*T.cd*60,(CEN[o][1]-T.DE0)*60)
        d=pd.read_csv(f'cfht_stars_{o}.csv');e=T.prep2(d,16.5);j0=e.index[e.source_id==T.TID][0];C=[i for i in e.index if e.ruwe[i]<1.2 and 16.5<e.G[i]<19.2 and i!=j0];print(o,'t %.4f'%d.t[0],'centre',np.round(cen,1),'target edge px',e.px[j0],e.py[j0])
        for nm,kw in V.items():
            z,n,rms,a=solve(e,j0,cen,**kw);c=np.array([solve(e,j,cen,**kw)[0] for j in C]);md=np.median(c,0);sd=1.48*np.median(abs(c-md),0);print('  %-8s E %.1f N %.1f ref %d rms %.1f a %s | %d controls med %.1f %.1f scatter %.1f %.1f'%(nm,*z,n,rms,np.round(a,2),len(C),*md,*sd))
