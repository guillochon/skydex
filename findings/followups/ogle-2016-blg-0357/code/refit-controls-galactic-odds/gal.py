"""Lens class odds: posterior samples reweighted by a bar + thin/thick disc model, event rate, present-day mass functions and the blended light.
Priors are listed in the constants below. Number densities use mass density (Msun/pc3): bar 1.23 exp(-r_s^2/2) (Han & Gould), thin disc .043 local."""
import sys,json; sys.path.insert(0,'code')
from quiet import quiet; quiet()
from model import *
from astropy.coordinates import SkyCoord
import astropy.units as u
K=4.74047; R0,Z0,V0=8.2,.02,233.; US=np.array([11.1,12.2,7.3]); c0=SkyCoord(ra=264.674389*u.deg,dec=-35.506719*u.deg); l,b=c0.galactic.l.rad,c0.galactic.b.rad
g_=SkyCoord(ra=[c0.ra.deg]*2*u.deg,dec=[c0.dec.deg]*2*u.deg,pm_ra_cosdec=[1.,0]*u.mas/u.yr,pm_dec=[0,1.]*u.mas/u.yr).galactic; G=np.array([g_.pm_l_cosb.value,g_.pm_b.value])
el=np.array([-np.sin(l),np.cos(l),0]); eb=np.array([-np.sin(b)*np.cos(l),-np.sin(b)*np.sin(l),np.cos(b)]); BAR=np.radians(30)
def geom(D):
    X=D*np.cos(b)*np.cos(l); y=D*np.cos(b)*np.sin(l); x=R0-X; return x,y,np.hypot(x,y),D*np.sin(b)+Z0      # x toward Sun from centre, y toward l=90
def dens(D):
    x,y,R,z=geom(D); xb=x*np.cos(BAR)+y*np.sin(BAR); yb=-x*np.sin(BAR)+y*np.cos(BAR)      # near end at positive l
    rs=(((xb/1.58)**2+(yb/.62)**2)**2+(z/.43)**4)**.25; hole=1-np.exp(-(R/2.)**2)
    return np.array([.043*np.exp(-(R-R0)/2.6-abs(z)/.30)*hole,.043*.12*np.exp(-(R-R0)/2.0-abs(z)/.90)*hole,1.23*np.exp(-.5*rs**2)])
def pvel(D,mE,mN,c,kick=0.):
    ml=G[0,0]*mE+G[0,1]*mN; mb=G[1,0]*mE+G[1,1]*mN; x,y,R,z=geom(D); er=np.array([-x/R,y/R,0*R]); ep=np.array([y/R,x/R,0*R])     # axes: U toward centre, V, W
    s=np.exp((R0-R)/8.)
    if c==0: S=(38*s,26*s,20*s); v=V0-12*s*s
    if c==1: S=(65*s**.5,50*s**.5,40*s**.5); v=V0-50*s
    if c==2: S=(115+0*R,110+0*R,100+0*R); v=np.minimum(45*R,90)
    m=ep*v-(US+np.array([0,V0,0]))[:,None]; a,q=el@m/(K*D),eb@m/(K*D)
    A=lambda p,r:sum((si**2+kick**2)*(p@e)*(r@e) for si,e in zip(S,(er,ep,np.array([0*R,0*R,1+0*R]))))/(K*D)**2
    ll,bb,lb=A(el,el),A(eb,eb),A(el,eb); X,Y=ml-a,mb-q; d=ll*bb-lb**2
    return np.exp(-.5*(bb*X*X+ll*Y*Y-2*lb*X*Y)/d)/(2*np.pi*np.sqrt(d))
# main sequence (Pecaut & Mamajek-like, approximate) M, M_G, M_I
MS=np.array([[.1,15.6,13.6],[.2,12.1,10.5],[.3,10.7,9.2],[.5,8.9,7.6],[.6,7.8,6.75],[.7,6.9,6.05],[.8,6.05,5.35],[.9,5.3,4.7],[1.,4.65,4.12],[1.1,4.25,3.78],[1.2,3.9,3.45],[1.3,3.5,3.1],[1.4,3.1,2.75],[1.5,2.75,2.45],[1.7,2.2,1.95],[2.,1.5,1.35],[3.,.0,.05]])
Mg=lambda m:np.interp(m,MS[:,0],MS[:,1]); Mi=lambda m:np.interp(m,MS[:,0],MS[:,2])
IS,GS=14.707,16.089                       # baseline
def pdmf(M,top):                            # stars per ln M, normalised to 1 star above .08; steepened above 1 Msun, cut at turn-off 'top'
    f=lambda m:np.where(m<.5,2*m**-1.3,np.where(m<1,m**-2.3,m**-4.5))*(m>.08)*(1/(1+np.exp((m-top)/.03)))*m
    x=np.exp(np.linspace(np.log(.08),np.log(8),2000)); return f(M)/np.trapezoid(f(x),np.log(x))
TOP=(2.5,1.0,1.1)
xm=np.exp(np.linspace(np.log(.09),np.log(6),160))
def pairmf(top):                            # total mass of a close pair, flat mass ratio .1-1; returns per ln Mtot and mean light
    q=np.linspace(.1,1,46); return np.array([np.mean(pdmf(m/(1+q),top)) for m in xm])
PM=[pairmf(t) for t in TOP]
def gau(M,m,s): return np.exp(-.5*((M-m)/s)**2)/s/2.5066*M
def lnmf(M,cl,c,o):
    if cl=='star': return .85*pdmf(M,TOP[c])
    if cl=='pair': return .15*np.interp(M,xm,PM[c])
    if cl=='WD': return (.07,.15,.17)[c]*(.85*gau(M,.62,.10)+.15*gau(M,.9,.17))*(M<1.38)
    if cl=='NS': return (.007,.007,.010)[c]*o.get('fns',1)*(.75*gau(M,1.35,.12)+.25*gau(M,1.8,.25))*(M>1.1)*(M<2.3)
    if cl=='BH': return .0015*(.9*gau(M,8.,3.)+.1/np.log(5/2.3)*(M<5))*(M>2.3)
def load(tag,n=40000,seed=0):
    z=np.load(f'mc_{tag}.npz'); r=np.random.default_rng(seed); i=r.choice(len(z['X']),min(n,len(z['X'])),False); X,th=z['X'][i],z['th'][i]; F=Fit(); C=np.empty((len(i),5))
    for j in range(len(i)):
        F.ja=np.exp(X[j,7]); W=1/np.hypot(ew,F.ja); B=M5*W[:,None]; N=np.linalg.inv(B.T@B); C[j]=N@(B.T@((w-th[j]*F.kern(X[j]))*W))+np.linalg.cholesky(N)@r.normal(size=5)
    return X,th,C
def run(X,th,C,o={},K2=6,seed=1,keep=False):
    r=np.random.default_rng(seed); X,th,C=(np.repeat(q,K2,0) for q in (X,th,C)); n=len(X); p=np.hypot(X[:,3],X[:,4]); M=th/KAPPA/p; mu=th/np.exp(X[:,2])*365.25
    # conditional Gaussian of blends given the rest, from the samples themselves
    Q=np.c_[np.ones(n),X[:,:5],X[:,1]**2,X[:,1]*X[:,2]]; H,*_=np.linalg.lstsq(Q,X[:,5:7],rcond=None); mg_=Q@H; Cg=np.cov((X[:,5:7]-mg_).T)+np.eye(2)*.004**2; Ci=np.linalg.inv(Cg); dt=np.linalg.det(Cg)
    # source distance drawn uniformly, weighted by parallax, position and motion
    DS=r.uniform(5,13,n); piS=C[:,2]+o.get('zp',.04); 
    # C[:,2] was drawn from its own posterior: turn into a likelihood for DS with the leftover error of the mean
    sp_=np.std(C[:,2]); mp=np.mean(C[:,2])+o.get('zp',.04); lS=np.exp(-.5*((1/DS-mp)/np.hypot(sp_,.02))**2)
    piL=1/DS+th*p; DL=1/piL; mSE,mSN=C[:,3],C[:,4]; ph=np.arctan2(X[:,4],X[:,3]); mLE,mLN=mSE+mu*np.sin(ph),mSN+mu*np.cos(ph)
    dS=dens(DS); s=sum(dS[c]*pvel(DS,mSE,mSN,c) for c in range(3))*DS**(2-1.5)*lS
    dL=dens(DL); dL[2]*=o.get('bar',1); base=s*DL**4*(th*p)*mu**2*th*mu/(p*p*th)
    AI=o.get('AI',2.15); hz=.125; sb=abs(np.sin(b)); ext=lambda D:np.minimum(1,(1-np.exp(-D*sb/hz))/(1-np.exp(-8*sb/hz)))*AI
    a=ext(DL); dm=5*np.log10(DL*100); amb=np.where(r.random(n)<.10,np.exp(r.uniform(np.log(.005),np.log(.15),n)),0.); sc=r.normal(0,.25,n)
    out={}; q=r.uniform(.1,1,n)
    for cl in o.get('cls',('star','pair','WD','NS','BH')):
        if cl=='star': fI,fG=10**(-.4*(Mi(M)+sc+dm+a-IS)),10**(-.4*(Mg(M)+sc+dm+1.42*a-GS))
        elif cl=='pair': m1,m2=M/(1+q),M*q/(1+q); fI,fG=(10**(-.4*(Z(m1)+sc+dm+k*a-B))+10**(-.4*(Z(m2)+sc+dm+k*a-B)) for Z,k,B in ((Mi,1,IS),(Mg,1.42,GS)))
        else: fI=fG=np.zeros(n)
        if o.get('nolight'): gl=1.
        else: d=np.c_[fI+amb,fG+amb]-mg_; gl=np.exp(-.5*np.einsum('ij,jk,ik->i',d,Ci,d))/(2*np.pi*np.sqrt(dt))
        W=np.zeros((3,n)); kk=o.get('kick',200) if cl=='NS' else (80 if cl=='BH' else 0)
        for c in range(3):
            D_=dL[c]
            if cl=='NS' and c==0 and kk>100: D_=dL[0]*0+.35*.043*np.exp(-(geom(DL)[2]-R0)/2.6-abs(geom(DL)[3])/.86)*.35/.35   # kicks puff the disc up: scale height ~.86 kpc, same surface density
            W[c]=base*D_*pvel(DL,mLE,mLN,c,kk)*lnmf(M,cl,c,o)*gl
        out[cl]=W
    if keep: return out,dict(M=M,DL=DL,DS=DS,mu=mu,th=th,p=p,ph=ph,mLE=mLE,mLN=mLN,X=X,C=C)
    return out
def wq(x,w,q=(16,50,84)): i=np.argsort(x); c=np.cumsum(w[i]); return np.interp(np.array(q)/100*c[-1],c,x[i])
if __name__=='__main__':
    import os
    if os.path.exists('field.csv'):   # Gaia DR4 cone of 0.12 deg, not included
     f=pd.read_csv('field.csv'); q=f[(f.phot_g_mean_mag<17.5)&(f.bp_rp>2.6)&(f.pmra_error<.1)]; ml=G[0,0]*q.pmra+G[0,1]*q.pmdec; mb=G[1,0]*q.pmra+G[1,1]*q.pmdec
     sig=lambda v:1.4826*np.median(abs(v-np.median(v))); print('field giants',len(q),'mu_l %.2f+-%.2f mu_b %.2f+-%.2f'%(ml.median(),sig(ml),mb.median(),sig(mb)))
    for D in (4.,6.,8.,9.):
        D_=np.array([D]); gx=np.arange(-25,20,.5); E,N=[a.ravel() for a in np.meshgrid(gx,gx)]
        for c in range(3):
            v=pvel(np.full(E.size,D),E,N,c); L_=G[0,0]*E+G[0,1]*N; B_=G[1,0]*E+G[1,1]*N; mL,mB=(v*L_).sum()/v.sum(),(v*B_).sum()/v.sum()
            print(D,'thin thick bar'.split()[c],'rho %.4f'%dens(D_)[c][0],'int %.2f'%(v.sum()*.25),'mu_l %.1f+-%.1f mu_b %.1f+-%.1f'%(mL,((v*L_**2).sum()/v.sum()-mL**2)**.5,mB,((v*B_**2).sum()/v.sum()-mB**2)**.5))
    m,pz=load('two_m',20000),load('two_p',20000); dl=float(sys.argv[1]) if len(sys.argv)>1 else -4.0
    for lab,o in (('base',{}),('no light term',dict(nolight=1)),('NS no kick',dict(kick=0)),('NS kick 100',dict(kick=100)),('NS kick 300',dict(kick=300)),('bar x0.5',dict(bar=.5)),('A_I 1.8',dict(AI=1.8)),('A_I 2.5',dict(AI=2.5))):
        a,A_=run(*m,o,keep=True); e,E_=run(*pz,o,keep=True); f=np.exp(dl); tot=sum(v.sum() for v in a.values())+f*sum(v.sum() for v in e.values())
        P={k:round(float((a[k].sum()+f*e[k].sum())/tot),4) for k in a}; wt=np.r_[sum(v.sum(0) for v in a.values()),f*sum(v.sum(0) for v in e.values())]; J=lambda k:np.r_[A_[k],E_[k]]
        print(f'{lab:14s}',P,'P(u0+) %.3f'%(f*sum(v.sum() for v in e.values())/tot),'M',wq(J('M'),wt).round(2),'DL',wq(J('DL'),wt).round(2),'DS',wq(J('DS'),wt).round(1),'thE',wq(J('th'),wt).round(2),'neff',int(wt.sum()**2/(wt**2).sum()),'lens pop',(sum(v.sum(1) for v in a.values())/sum(v.sum() for v in a.values())).round(2),flush=True)
        if lab=='base':
            for k in a: ww=a[k].sum(0); print('   ',k,'M',wq(A_['M'],ww).round(2),'DL',wq(A_['DL'],ww).round(2),'pop',(a[k].sum(1)/ww.sum()).round(2),'neff',int(ww.sum()**2/(ww**2).sum()))
            ml=G[0,0]*A_['mLE']+G[0,1]*A_['mLN']; mb=G[1,0]*A_['mLE']+G[1,1]*A_['mLN']; print('   flat-prior lens mu_l',np.percentile(ml,[16,50,84]).round(1),'mu_b',np.percentile(mb,[16,50,84]).round(1),'v_b km/s',np.percentile(K*A_['DL']*mb+7.3,[16,50,84]).round(0),'DL flat',np.percentile(A_['DL'],[16,50,84]).round(1))
