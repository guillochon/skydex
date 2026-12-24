"""Weighted fit of pm (and parallax) to ground epochs; residuals are relative to the Gaia pm-only model, scatter per image from field stars of like magnitude."""
from pm import *
D=np.load('pm.npz');m,E,b=D['m'],D['E'],D['b'];i0=np.where(g['id']==TID)[0][0]
T0=(m-51544.5)/365.25+2000-2018.3;P=np.array([pf(q) for q in m])
like=np.isfinite(E).all(2)&(abs(gm-gm[i0])<.35)[None];like[:,i0]=False
S=np.array([[1.4826*np.median(abs(E[k][like[k]][:,j]-np.median(E[k][like[k]][:,j]))) for j in(0,1)] for k in range(len(m))]);S=np.hypot(S,5)
Z=np.array([np.median(E[k][like[k]],0) for k in range(len(m))])*0
def fit(i,plx=True):
    k=np.isfinite(E[:,i]).all(1)
    if k.sum()<10:return None
    n=k.sum();o=np.zeros(n);A=np.r_[np.c_[np.ones(n),o,T0[k],o,P[k,0]],np.c_[o,np.ones(n),o,T0[k],P[k,1]]];y=np.r_[E[k,i,0],E[k,i,1]];s=np.r_[S[k,0],S[k,1]]
    if not plx:A=A[:,:4]
    w=1/s
    for _ in range(3):
        C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None]));p=C@((A*w[:,None]).T@(y*w));r=(y-A@p)*w;c2=(r**2).sum()
        break
    return p,np.sqrt(np.diag(C)),c2,2*n-A.shape[1]
if __name__=='__main__':
    print(len(m),'images');t=fit(i0);t4=fit(i0,False)
    cs=[(fit(i),i) for i in np.where((abs(gm-gm[i0])<.35)&(np.arange(len(gm))!=i0))[0]];cs=[c for c in cs if c[0] and c[0][2]/c[0][3]<3]
    a=np.array([c[0][0] for c in cs]);e=np.array([c[0][1] for c in cs]);print('controls',len(cs),'chi2/n med',np.median([c[0][2]/c[0][3] for c in cs]))
    sd=1.4826*np.median(abs(a-np.median(a,0)),0);print('control scatter dpmE,dpmN,plx',sd[2:],'formal',np.median(e,0)[2:],'medians',np.median(a,0)[2:])
    print('target chi2 %.1f/%d dpm E %.1f N %.1f plx %.1f +- formal'%(t[2],t[3],*t[0][2:]),t[1][2:])
    a4=np.array([fit(c[1],False)[0] for c in cs]);sd4=1.4826*np.median(abs(a4-np.median(a4,0)),0);print('no-plx dpm',t4[0][2:],'ctrl scatter',sd4[2:])
    # known nearby stars as positive control
    for i in np.where((g['parallax']>5)&(g['parallax']/g['parallax_error']>10)&(gm>16)&(gm<20.5))[0]:
        q=fit(i)
        if q:print('  plx control G %.1f gaia %.1f ground %.1f+-%.1f'%(gm[i],g['parallax'][i],q[0][4],q[1][4]))
