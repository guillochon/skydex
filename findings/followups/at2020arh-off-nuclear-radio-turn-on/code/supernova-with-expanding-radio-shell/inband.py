import sys;sys.path.insert(0,'scripts')
from vl_an import *
import pandas as pd
m=pd.read_csv('casda/mid.csv');print(len(m),m.total_flux.median(), m.columns[28:].tolist()[:12])
C=json.load(open('raw/vl_field.json'));im=L('vl/se3.2_tt0.fits');t=L('vl/se3.2_tt1.fits');t2=L('vl/se2.2_tt1.fits');i2=L('vl/se2.2_tt0.fits')
rg=np.random.default_rng(1);off=rg.uniform(-700,700,(600,2));s1=mad(np.array([forced(t,RA+a/3600/c,DE+b/3600) for a,b in off]));o=[]
for (r,d),A in C:
    f=fit(im,r,d);u=(r+f['x']/3600/c,d+f['y']/3600);k=np.hypot((m.ra-u[0])*c,m.dec-u[1])*3600;j=k.idxmin()
    if k[j]>4 or f['A']<1.8 or ((k<30).sum()>1):continue
    I=fit(im,r,d,True)['I']/1.03;q=m.loc[j];o.append(dict(S3=I,S137=q.total_flux,wide=np.log(I/q.total_flux)/np.log(3/1.3675),inb=forced(t,*u)/forced(im,*u),e=s1/f['A'],inb2=forced(t2,*u)/forced(i2,*u),sep=k[j]))
o=pd.DataFrame(o).round(2);print(o.to_string());dd=o.inb-o.wide;print('inband-wide median %.2f mad %.2f'%(dd.median(),1.4826*(dd-dd.median()).abs().median()),'chi',(dd/o.e).round(1).tolist());o.to_csv('raw/inband_controls.csv',index=False)
