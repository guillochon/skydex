"""Joint fit: expanding self-absorbed source to all VLASS fluxes, VLASS in-band slopes and the entry's ASKAP fluxes. Launch date free."""
import numpy as np,emcee,json,csv
from ssa import shape,slope,peakx,chev,C
Z=1.0598;yr=lambda m:2000+(m-51544.5)/365.25
S=[(58594.805,3.0,.112,.133)] ;SV=[(59525.243,2.25/1.03,.123,.05),(60489.446,7.06/1.05,.144,.04)]
AL=[(59525.243,2.26,.37),(60489.446,.83,.23)]
AS=[(float(r['mjd']),float(r['freq_MHz'])/1e3,float(r['forced_mJy_beam']),float(r['rms_mJy_beam'])) for r in csv.DictReader(open('radio_photometry.csv')) if r['survey'].startswith('ASKAP') and r['included']=='yes']
D=[(yr(t),nu,s,e) for t,nu,s,e in S]+[(yr(t),3.,s,np.hypot(e,k*s)) for t,s,e,k in SV]+[(yr(t),nu,s,np.hypot(e,.08*s)) for t,nu,s,e in AS]
D=np.array(D);T2=yr(60489.446);TO=yr(58866);TA=np.array([(yr(t),a,e) for t,a,e in AL])
gx={p:peakx(p) for p in np.round(np.arange(2.0,3.41,.05),2)}
def model(th):
    l,m,a,n2,F2,p=th;xp=gx[round(round(p/.05)*.05,2)];b=(m-a)/(9/19);h=shape(xp,p)
    def nf(t):u=np.clip((t-l)/(T2-l),1e-6,None);return n2*u**-a,F2*u**b
    n,F=nf(D[:,0]);f=np.where(D[:,0]>l,F*shape(np.clip(D[:,1]/n*xp,1e-3,50),p)/h,0.)
    n,_=nf(TA[:,0]);al=np.where(TA[:,0]>l,slope(np.clip(3./n*xp,.05,50),p),0);return f,al
LO=2016.
def lp(th,launch=None,mlo=.4):
    l,m,a,n2,F2,p=th
    if not(LO<l<2021.7 and mlo<m<1 and 0<a<3 and .5<n2<30 and .5<F2<100 and 2.1<p<3.3 and (m-a)/(9/19)<8):return -np.inf
    f,al=model(th);return -.5*(((D[:,2]-f)/D[:,3])**2).sum()-.5*(((TA[:,1]-al)/TA[:,2])**2).sum()-np.log(n2*F2)
def run(seed,fix=None):
    rg=np.random.default_rng(seed);np.random.seed(seed);x0=np.array([2020.0,.7,.6,3.8,7.5,2.7]);p0=x0+rg.normal(size=(40,6))*[.5,.05,.05,.1,.2,.1]
    f=lp if fix is None else (lambda t:lp(np.r_[fix,t[1:]])-.5*(t[0]-fix)**2)
    s=emcee.EnsembleSampler(40,6,f,moves=[(emcee.moves.DEMove(),.8),(emcee.moves.DESnookerMove(),.2)]);s.run_mcmc(p0,6000);c=s.get_chain(discard=1500,flat=True,thin=5);L=s.get_log_prob(discard=1500,flat=True,thin=5);return c,L,s.get_autocorr_time(quiet=True).max()
if __name__=='__main__':
    O={}
    for sd in(1,2):
        c,L,t=run(sd);q=np.percentile(c,[2.5,16,50,84,97.5],axis=0);print('free launch seed',sd,'tau %.0f'%t);[print('  ',n,np.round(q[:,i],3)) for i,n in enumerate(['launch','m','a','nu2','F2','p'])]
        l=c[:,0]
        print('  P(launch>2020.5,2021)',(l>2020.5).mean(),(l>2021).mean(),'P(<2019.3)',(l<2019.3).mean(),'for m>.6: launch',np.percentile(l[c[:,1]>.6],[2.5,16,50,84,97.5]).round(2))
    O['free']=q.tolist()
    c,L,t=run(3,TO);q=np.percentile(c,[2.5,16,50,84,97.5],axis=0);print('launch fixed',round(TO,2));[print('  ',n,np.round(q[:,i],3)) for i,n in enumerate(['-','m','a','nu2','F2','p']) if i];O['fixed']=q.tolist()
    b=c[L.argmax()].copy();b[0]=TO;f,al=model(b);chi=((D[:,2]-f)/D[:,3])**2;print('chi2',chi.sum()+(((TA[:,1]-al)/TA[:,2])**2).sum(),len(D)+2,'best',b.round(3),'alphas',al)
    for d,ff,x in zip(D,f,chi):print('  %.2f %.3f obs %.2f+-%.2f mod %.2f chi2 %.1f'%(*d,ff,x))
    O['best']=b.tolist();s=[]
    for z in(.0393,.0479,.0598,.0717,.0803):
        DL=C.luminosity_distance(z).value;R,B,U=chev(c[:,4],c[:,3],DL,z,.1,.1);t=(T2-TO)/(1+z)*365.25*86400;v=R/t/2.998e10;L3=4*np.pi*(DL*3.0857e24)**2*7.06/1.05*1e-26/(1+z)
        s.append(dict(z=z,DL=DL,R=np.median(R),B=np.median(B),U=np.median(U),v=np.median(v),L3=L3,Rse=float(R.std()/R.mean())));print({k:'%.3g'%w for k,w in s[-1].items()})
    O['z']=s;json.dump(O,open('raw/joint.json','w'),default=float)
