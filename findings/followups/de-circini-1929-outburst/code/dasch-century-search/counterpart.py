"""Present-day star: Gaia DR4 variability class and epoch photometry, SMARTS photometry, XMM-Newton OM position, and the 1.66971 d period test.
Inputs: gaiadr4.vari_classifier_result within 0.5 deg -> gaia/cls.ecsv; DR4 epoch photometry (DATAMODEL_STANDARD) -> gaia/EPOCH_PHOTOMETRY_<id>_0.ecsv;
decir.stout from the SMARTS Nova Atlas page of DE Cir; P0555690901OMX000OBSMLI0000.FTZ from the XMM-Newton Science Archive."""
import json,sys,numpy as np; from astropy.table import Table; from astropy.io import fits; from astropy.timeseries import LombScargle as L
SM,OM=sys.argv[1:3]; out={}
t=Table.read('gaia/cls.ecsv'); p=np.asarray(t['prob_cv'].filled(0) if hasattr(t['prob_cv'],'filled') else t['prob_cv'],float); s=np.asarray(t['source_id']).astype(str); i=int(np.where(s=='5875274742759861632')[0][0])
out['gaia_class']=dict(prob_cv=float(p[i]),rank=int((p>p[i]).sum()+1),of=len(p),NW_in_table=bool((s=='5875274747102303616').any()))
def test(T,m,e,P0,tol,n=1000):
    f=np.linspace(1/P0-tol,1/P0+tol,61); o=L(T,m,e).power(f).max(); r=np.random.default_rng(0); q=[]
    for _ in range(n): k=r.permutation(len(m)); q.append(L(T,m[k],None if e is None else e[k]).power(f).max())
    return float(o),float((np.array(q)>=o).mean())
t=Table.read('gaia/EPOCH_PHOTOMETRY_5875274742759861632_0.ecsv'); g=lambda c:np.asarray(t[c].filled(np.nan) if hasattr(t[c],'filled') else t[c],float)
T,m,e=g('g_obs_time'),g('g_mag'),1.0857/g('g_flux_over_error'); k=np.isfinite(T*m*e); T,m,e=T[k],m[k],np.hypot(e[k],.03); o,q=test(T,m,e,1.66971,.0015); out['gaia_epoch']=dict(n=len(m),G_pct_5_50_95=np.percentile(m,[5,50,95]).round(2).tolist(),power_at_1p66971=o,permutation_p=q)
D={}
for l in open(SM):
    c=l.split()
    try: a=(float(c[0]),float(c[2]))
    except (ValueError,IndexError): continue
    if a[1]>10: D.setdefault(c[1],[]).append(a)
for b in 'BVRI':
    a=np.array(D[b]); o,q=test(a[:,0],a[:,1],None,1.66971,4e-4,300); out['smarts_'+b]=dict(n=len(a),median=float(np.median(a[:,1])),pct_2_98=np.percentile(a[:,1],[2,98]).round(2).tolist(),power_at_1p66971=o,permutation_p=q)
P=(229.46949641454125,-61.954538336695855); NW=(229.46876986434134,-61.954288608227046); c=np.cos(np.radians(61.95452)); off=lambda ra,de,q=P:((ra-q[0])*3600*c,(de-q[1])*3600)
q=fits.open(OM)[1].data; e=np.hypot(*off(q['RA_CORR'],q['DEC_CORR'])); g=Table.read('gaia/fieldB.ecsv'); F=lambda n:np.nan_to_num(np.asarray(g[n].filled(0) if hasattr(g[n],'filled') else g[n],float)); y=2009.12; gr=F('ra')+F('pmra')*(y-2016)/3.6e6/c; gd=F('dec')+F('pmdec')*(y-2016)/3.6e6; Z=[]
for i in range(len(q)):
    x,w=(gr-q['RA_CORR'][i])*3600*c,(gd-q['DEC_CORR'][i])*3600; k=np.hypot(x,w).argmin()
    if np.hypot(x[k],w[k])<2.5 and e[i]>3: Z.append((-x[k],-w[k]))
Z=np.array(Z); md=np.median(Z,0); i=e.argmin(); v=np.array(off(q['RA_CORR'][i],q['DEC_CORR'][i]))-md-np.array([-3.994,-4.248])*(y-2017.5)/1000
out['xmm_om']=dict(matches=len(Z),r68=float(np.percentile(np.hypot(*(Z-md).T),68)),from_P=float(np.hypot(*v)),from_NW=float(np.hypot(*(v-np.array(off(*NW))))),raw_from_P=float(e[i]))
json.dump(out,open('counterpart.json','w'),indent=1); print(json.dumps(out,indent=1))
