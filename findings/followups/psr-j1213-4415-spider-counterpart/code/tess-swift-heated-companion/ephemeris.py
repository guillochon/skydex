"""Final ephemeris. TCB->TDB for Gaia; first-harmonic phase; errors for chosen dates; leave-one-out."""
import numpy as np,re
s=open('ephemeris_base.py').read().replace("t=g.g_obs_time.to_numpy()+55197.0","t=g.g_obs_time.to_numpy()+55197.0;t=t-1.550519768e-8*(t-43144.0003725)")
import io,contextlib;BUF=io.StringIO()
with contextlib.redirect_stdout(BUF):exec(s)
print('\n'.join(l for l in BUF.getvalue().splitlines() if l.startswith(('Gaia','deg','P=','mean'))))
q,cv=np.polyfit(N,ph,1,w=1/er,cov='unscaled');Nm=-cv[0,1]/cv[0,0];print('uncorrelated epoch N=',Nm,'date',T0+Nm*P0)
Nr=round(Nm);Tr=T0+(Nr+q[1]+q[0]*Nr)*P0;print('Tref %.5f +- %.5f'%(Tr,np.sqrt(cv[1,1]+2*Nr*cv[0,1]+Nr**2*cv[0,0])*P0),'P %.9f +- %.9f'%(P0*(1+q[0]),np.sqrt(cv[0,0])*P0))
for d in(56500,58500,60638,61400,61800):
    n=(d-T0)/P0;print(d,'phase error (s) %.0f'%(np.sqrt(cv[1,1]+2*n*cv[0,1]+n*n*cv[0,0])*P0*86400))
for k in range(len(ep)):
    m=np.arange(len(ep))!=k;qq=np.polyfit(N[m],ph[m],1,w=1/er[m]);print('without',k,'P %.9f'%(P0*(1+qq[0])),'residual of omitted %.1f sigma'%((ph[k]-np.polyval(qq,N[k]))/er[k]))
mt=np.arange(len(ep))>0;qq,cc=np.polyfit(N[mt],ph[mt],1,w=1/er[mt],cov='unscaled');print('TESS only P %.9f +- %.9f'%(P0*(1+qq[0]),np.sqrt(cc[0,0])*P0),' chi2 for finder P (free T0):',min((((ph-a)/er)**2).sum() for a in np.linspace(-.05,.05,2001)))
print('Gaia only slope test: P from Gaia');
