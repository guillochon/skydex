import numpy as np,warnings;warnings.filterwarnings('ignore')
import ppxf.ppxf_util as util,ppxf.sps_util as lib
from ppxf.ppxf import ppxf
d=np.load('raw/desi_J0738_0.npz');w,f,iv=d['w'],d['f'],d['iv'];z=.197988
m=(w>4000*(1+z))&(w<6900*(1+z));w,f,iv=w[m]/(1+z),f[m],iv[m]
bad=iv<=0;e=np.where(bad,np.nanmedian(iv[~bad])**-.5*10,np.maximum(iv,1e-9)**-.5);f=np.where(bad,np.interp(w,w[~bad],f[~bad]),f)
g,ln,vs=util.log_rebin(w,f);g2,_,_=util.log_rebin(w,e**2,velscale=vs);n=np.sqrt(g2[:len(g)]);lam=np.exp(ln);med=np.median(g);g/=med;n/=med
s=lib.sps_lib('tmpl/spectra_emiles_9.0.npz',vs,2.51*0+1.6/(1+z),norm_range=[5070,5950]);st=s.templates.reshape(s.templates.shape[0],-1)
gas,names,_=util.emission_lines(s.ln_lam_temp,[lam[0],lam[-1]],1.6/(1+z),tie_balmer=False)
gm=~np.isin(np.arange(len(g)),np.where(n>5*np.median(n))[0])
for lo,hi,tag in((4000,6900,'full'),(4000,5600,'blue'),(5000,6500,'red')):
    k=gm&(lam>lo)&(lam<hi);T=np.column_stack([st,gas]);c=[0]*st.shape[1]+[1]*gas.shape[1]
    for reg in(0,):
        p=ppxf(T,g,n,vs,[[0,200],[0,150]],goodpixels=np.where(k)[0],moments=[2,2],degree=8,mdegree=0,lam=lam,lam_temp=s.lam_temp,component=c,gas_component=np.array(c)>0,gas_names=names,quiet=True)
        x=p.chi2**.5;print(tag,'V,sig star',np.round(p.sol[0],0),'+-',np.round(p.error[0]*x,0),'gas',np.round(p.sol[1],0),np.round(p.error[1]*x,0),'chi2',round(p.chi2,2),'S/N',round(float(np.median(g/n)),1))
    if tag=='full':
        cont=p.bestfit-p.gas_bestfit
        for a,fl,er in zip(names,p.gas_flux,p.gas_flux_error):
            print('   ',a,'flux/err %.1f'%(fl/er/x),'flux %.2f'%(fl*med))
        # error by residual bootstrap
        rng=np.random.default_rng(1);S=[];R=g-p.bestfit
        for i in range(12):
            q=ppxf(T,p.bestfit+rng.normal(size=len(g))*n*x,n,vs,[[0,200],[0,150]],goodpixels=np.where(k)[0],moments=[2,2],degree=8,lam=lam,lam_temp=s.lam_temp,component=c,gas_component=np.array(c)>0,gas_names=names,quiet=True);S.append(q.sol[0][1])
        print('   boot sigma',np.mean(S),np.std(S));np.savez('raw/ppxf.npz',lam=lam,g=g*med,cont=cont*med,best=p.bestfit*med,n=n*med)
