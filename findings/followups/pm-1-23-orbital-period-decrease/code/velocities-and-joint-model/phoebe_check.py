"""PHOEBE 2.4.17 comparison. Args: a|b|c, then equivalent radii of star 1 and 2 (units of a) from binary_model. Prints V fluxes at 40 phases."""
import sys,json,numpy as np,phoebe; phoebe.logger('ERROR')
from phoebe import u
which=sys.argv[1]; p=np.linspace(0,1,41)[:-1]; T1,T2=35e3,45e3; q=.25
if which=='c':
    b=phoebe.default_contact_binary(); b['q@binary']=q; b['incl@binary']=65; b['sma@binary@component']=10; b['requiv@primary@component']=float(sys.argv[2])*10
else:
    b=phoebe.default_binary(); b['q@binary']=q; f1,f2,i=dict(a=(.6,.4,85),b=(.95,.9,68))[which]; b['incl@binary']=i
    b['requiv@primary']=f1; b['requiv@secondary']=f2
b['sma@binary@component']=10; b['period@binary']=1.2628
if which!='c':
    b['requiv@primary']=float(sys.argv[2])*10; b['requiv@secondary']=float(sys.argv[3])*10
b['teff@primary']=T1; b['teff@secondary']=T2
b.set_value_all('gravb_bol',1.); b.set_value_all('irrad_frac_refl_bol',1.)
b.add_dataset('lc',compute_phases=p,passband='Johnson:V')
b.set_value_all('ld_mode','manual'); b.set_value_all('ld_func','linear'); b.set_value_all('ld_coeffs',[.25]); b.set_value_all('ld_mode_bol','manual'); b.set_value_all('ld_func_bol','linear'); b.set_value_all('ld_coeffs_bol',[0.])
b.set_value_all('atm','blackbody'); b.set_value_all('ntriangles',3000)
b.run_compute(irrad_method='wilson' if which!='c' else 'wilson'); f=b.get_value('fluxes',context='model'); print('OUT'+json.dumps(list(map(float,f))))
