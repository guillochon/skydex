from calib import *;from final import match,decaps;import pandas as pd,json
rs=lambda v:1.4826*np.median(abs(v-np.median(v)));R={}
x=pd.read_csv('xp_f13_test.csv').set_index('source_id');v=cat('f13');v=v[np.isin(v['source_id'],x.index)];x=x.loc[[int(i) for i in v['source_id']]]
a=np.array(v['g'])-x['DR3_Decam_mag_g'].values;b=np.array(v['r'])-x['DR3_Decam_mag_r'].values;c=x['DR3_Decam_mag_g'].values-x['DR3_Decam_mag_r'].values;G=np.array(v['phot_g_mean_mag'])
for n,z in(('g',a),('r',b),('g-r',a-b)): print('GAVO-GaiaXPy',n,len(z),'med %.4f sd %.4f; slope %.3f value at .83 %.4f'%(np.median(z),rs(z),*np.polyfit(c-.83,z,1)))
s=[k for k in x.columns if 'dss' in k.lower() and 'mag' in k][:6]
cs=x[[k for k in s if k.endswith('_g')][0]].values-x[[k for k in s if k.endswith('_r')][0]].values;p=np.polyfit(c-.826,cs,1);print('SDSS g-r = %.3f + %.3f(c-.826), sd %.3f'%(p[1],p[0],np.std(cs-np.polyval(p,c-.826))))
# calibration subsets on the 2018 frames, aperture 0.6 FWHM
v=cat('f18');Z={}
for f,b_ in(('g18','g'),('r18','r')):
    p,ix=match(f,v);q=(ix>=0)&(np.array(p['G'])<17)&(np.array(p['G'])>15)&(np.array(p['peak'])<3e4);p=p[q];c_=v[ix[q]];t=dict(z=np.array(c_[b_])+2.5*np.log10(np.array(p['ap06'])),c=np.array(c_['g']-c_['r']),bp=np.array(p['bprp']),id=np.array(p['source_id']),r=np.hypot(p['x']-1345,p['y']-3692));Z[f]=t
def zp(t,m,deg=1):
    A=np.vander(t['c']-.826,deg+1,increasing=True);P,g,r,sd=rclip(A[m],t['z'][m],np.ones(m.sum()));return P[0],sd,g.sum()
base={}
for lab,fn,deg in(('all, linear',lambda t:t['c']>-9,1),('all, quadratic',lambda t:t['c']>-9,2),('0.6<g-r<1.05',lambda t:(t['c']>.6)&(t['c']<1.05),1),('g-r<0.95',lambda t:t['c']<.95,0),('g-r>0.95',lambda t:t['c']>.95,1),('within 100"',lambda t:t['r']<380,1),('beyond 100"',lambda t:t['r']>=380,1)):
    q=[zp(Z[f],fn(Z[f])&np.isfinite(Z[f]['z']),deg) for f in('g18','r18')];d=q[0][0]-q[1][0];base.setdefault('d',d);print(f"{lab:16s} zp g {q[0][0]:.3f} r {q[1][0]:.3f} n{q[0][2]}/{q[1][2]} -> change in g-r {d-base['d']:+.3f}");R[lab]=d-base['d']
# reddening: extra dependence on BP-RP at fixed g-r (reddened hot star vs cool star)
for f in Z:
    t=Z[f];m=np.isfinite(t['z']+t['bp']);A=np.c_[np.ones(m.sum()),t['c'][m]-.826,t['bp'][m]-np.polyval(np.polyfit(t['c'][m],t['bp'][m],2),t['c'][m])];P,g,r,sd=rclip(A,t['z'][m],np.ones(m.sum()));print(f,'BP-RP excess coefficient %.3f, spread of excess %.3f'%(P[2],rs(A[:,2])))
# faint real stars of target-like brightness: our g-r against DECaPS
pg,pr=Table.read('phot_g18.fits'),Table.read('phot_r18.fits');Dg,Dr=decaps(pg,'g18','g'),decaps(pr,'r18','r')
from astropy.wcs import WCS;import phot
wg=phot.load('g18')[2];wr=phot.load('r18')[2];gg=np.c_[wg.all_pix2world(np.nan_to_num(pg['x']),np.nan_to_num(pg['y']),0)];rr=np.c_[wr.all_pix2world(np.nan_to_num(pr['x']),np.nan_to_num(pr['y']),0)]
gg,rr=[q if q.shape[1]==2 else q.T for q in map(np.asarray,(gg,rr))]
k=np.array([np.cos(np.radians(56.7))*3600,3600]);d,i=cKDTree(rr*k).query(gg*k)
mg=29.550-2.5*np.log10(np.array(pg['ap06']));mr=(28.524-2.5*np.log10(np.array(pr['ap06'])))[i];ok=(d<.4)&(abs(mg-21.27)<.35)&(abs(mr-20.44)<.45)&np.isfinite(Dg)&np.isfinite(Dr[i])
off=(mg-mr)-(Dg-Dr[i]);u=off[ok];print('faint stars n%d our(g-r)-DECaPS med %+.3f+-%.3f sd %.3f p16-84/2 %.3f'%(ok.sum(),np.median(u),1.25*rs(u)/ok.sum()**.5,rs(u),np.diff(np.percentile(u,[16,84]))[0]/2))
np.savez('faint.npz',dec=(Dg-Dr[i])[ok],ours=(mg-mr)[ok])
# result and class odds
mu=.835;stat=.041;sysm=.02;s=np.hypot(stat,sysm);print('g-r %.3f +- %.3f'%(mu,s))
from scipy.stats import norm
for s_ in(s,.06):
    L=[norm.pdf(mu,m,np.hypot(np.sqrt(V),s_)) for m,V in((.609,.00434),(.902,.00674))]
    print('err %.3f NIRB %.2f sigma, NIRF %.2f sigma, ratio NIRF/NIRB %.1f'%(s_,(mu-.609)/np.hypot(.00434**.5,s_),(mu-.902)/np.hypot(.00674**.5,s_),L[1]/L[0]),{f'fNIRB={f}':round(L[1]*(1-f)/(L[1]*(1-f)+L[0]*f),2) for f in(.446,.6,.8,.9,.95)})
print('P(g-r SDSS<0.75) from error:',norm.cdf((.75-np.polyval(p_:=np.polyfit(c-.835,cs,1),0))/s))
