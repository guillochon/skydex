"""Test whether one long-period pulsator fits all 16 HST points. Needs numpy; add a file name to draw the plot data."""
import csv, os, numpy as np
R=list(csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'hst_lightcurve.csv'))))
def col(f,k): return np.array([float(r[k]) for r in R if r['filt']==f])
acs_w=1/col('F814W_ACS','psf_err')**2
acs=(col('F814W_ACS','psf_njy')*acs_w).sum()/acs_w.sum()+3.0   # controls sit at -3 nJy
ACS_ERR=11.0                                                 # scatter of the same 4-visit stack at control positions
xb,yb,eb=col('F350LP','mjd'),col('F350LP','ap_njy'),col('F350LP','ap_err')
xr=np.r_[col('F814W','mjd'),60240.]; yr=np.r_[col('F814W','ap_njy'),acs]; er=np.r_[col('F814W','ap_err'),ACS_ERR]
eb=np.hypot(eb,.03*yb); er[:-1]=np.hypot(er[:-1],.03*yr[:-1])
def model(x,T0,P,A,s): return 10**(-.4*A*((1-np.cos(2*np.pi*(x-T0)/P))/2)**s)
def scan(s,Ps,As,rho=(1,1.25,1.5)):
    B=np.full((len(Ps),len(As)),np.inf); best=(np.inf,)
    for i,P in enumerate(Ps):
        T=np.arange(56530,56560+min(P,140),2.)[:,None]
        for j,A in enumerate(As):
            m=model(xr[None],T,P,A,s); n=(m*yr/er**2).sum(1)/(m**2/er**2).sum(1); cr=(((yr-n[:,None]*m)/er)**2).sum(1)
            for r in rho:
                m=model(xb[None],T,P,A*r,s); k=(m*yb/eb**2).sum(1)/(m**2/eb**2).sum(1); c=cr+(((yb-k[:,None]*m)/eb)**2).sum(1); q=c.argmin()
                B[i,j]=min(B[i,j],c[q])
                if c[q]<best[0]: best=(c[q],T[q,0],P,A,r,n[q],k[q])
    return B,best
if __name__=='__main__':
    pk=yr[:-1].max(); print('2023 stack %.1f +- %.1f nJy; 3 sigma < %.0f; fade > %.1f mag'%(acs,ACS_ERR,acs+3*ACS_ERR,2.5*np.log10(pk/(acs+3*ACS_ERR))))
    Ps=np.arange(150,1501,10.); As=np.arange(1,6.1,.5); lim=10+2.5*20**.5
    print('16 points, 6 free parameters; fits kept if chi2 < %.1f'%lim)
    for s in (.7,1,1.5):
        B,b=scan(s,Ps,As); print('shape %.1f: best chi2 %.1f, P %.0f d, F814W swing %.1f mag'%(s,b[0],b[2],b[3]))
        for j,A in enumerate(As):
            ok=Ps[B[:,j]<lim]; print('   swing %.1f mag: min chi2 %6.1f, periods kept: %s'%(A,B[:,j].min(),'%.0f-%.0f d (not every value)'%(ok.min(),ok.max()) if len(ok) else 'none'))
