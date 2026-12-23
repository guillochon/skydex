# SALT3 fits with template covariance; usage fit2.py keep|drop|early
import sys; from snfit import *
mode=sys.argv[1]
def sel(d):
    k=np.ones(len(d[0]),bool)
    if mode=='drop': k&=d[1]!='f158'
    return [x[k] for x in d]
DD={c:sel(D[c]) for c in 'AB'};M=mk('salt3')
def m2(z,t,a,x1,c,d):
    M.set(z=z,t0=t,x0=a,x1=x1,c=c,mwebv=EBV);f,cv=M.bandfluxcov(d[1],d[0],zp=31.4,zpsys='ab');V=np.nan_to_num(cv)+np.diag(d[3]**2);r=d[2]-np.nan_to_num(f)
    s,l=np.linalg.slogdet(V);return r@np.linalg.solve(V,r),l-2*np.log(d[3]).sum()
from scipy.optimize import minimize
pr=lambda x1,c:x1**2+(c/.1)**2
def go(f,x0):
    b=None
    for x in x0:
        r=minimize(f,x,method='Nelder-Mead',options=dict(xatol=.01,fatol=.02,maxiter=500,initial_simplex=np.array([x]+[np.array(x)+np.eye(len(x))[i]*[2,.3,.7,.06,2,.3][i] for i in range(len(x))])))
        if b is None or r.fun<b.fun:b=r
    return b
for z in [float(v) for v in sys.argv[2].split(',')]:
    S={};
    for c,t in(('A',61383),('B',61400)):
        d=DD[c];w=one(M,'salt3',z,d,[t]);la=np.log(max(1e-5*w[2],1e-9));f=lambda p:sum(m2(z,p[0]+t,np.exp(p[1]),p[2],p[3],d))+pr(p[2],p[3]);S[c]=(go(f,[[w[1][0]-t,la,w[1][1],w[1][2]]]),t)
    out=[]
    if mode=="keep" and z==.771:
        for c in "AB": r,t=S[c];open(f"fit_{c}.txt","w").write(" ".join(map(str,(r.x[0]+t,np.exp(r.x[1]),r.x[2],r.x[3]))))
    for c in 'AB':
        r,t=S[c];p=r.x;ch=m2(z,p[0]+t,np.exp(p[1]),p[2],p[3],DD[c])[0];M.set(z=z,t0=p[0]+t,x0=np.exp(p[1]),x1=p[2],c=p[3]);mb=M.source_peakabsmag('bessellb','ab',cosmo=cosmo);st=mb+.14*p[2]-3.1*p[3];out.append((r.fun,ch,p[0]+t,p[2],p[3],mb,st))
    a,b=S['A'][0].x,S['B'][0].x
    g=lambda p:sum(m2(z,p[0]+61383,np.exp(p[1]),p[2],p[3],DD['A']))+sum(m2(z,p[4]+61400,np.exp(p[5]),p[2],p[3],DD['B']))+pr(p[2],p[3])
    L=go(g,[[a[0],a[1],(a[2]+b[2])/2,(a[3]+b[3])/2,b[0],b[1]]]);p=L.x
    print(mode,'z',z,*('%s: L %.1f chi2 %.1f t0 %.1f x1 %.2f c %.2f MB %.2f std %.2f |'%((c,)+o) for c,o in zip('AB',out)),'sum %.1f'%(out[0][0]+out[1][0]),'LENS L %.1f dt %.1f B/A %.2f x1 %.2f c %.2f'%(L.fun,p[4]+17-p[0],np.exp(p[5]-p[1]),p[2],p[3]),'n',len(DD['A'][0])*2,flush=True)
