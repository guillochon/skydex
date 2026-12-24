"""Compact, committable results: out/summary.json, out/samples.csv, out/best_model.csv from the full set of runs."""
import csv,json,os,sys,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import models as m, analyze as a
O=m.ROOT+'/out/'; AN=json.load(open(O+'analysis.json')); IS={k:json.load(open(O+f'is_pool_{k}.json')) for k in ('csm_shell','csm_wind','tde','magnetar') if os.path.exists(O+f'is_pool_{k}.json')}
R={'ni':['A_ni','B_ni','tw_11','tw_12','ts_11','ts_12'],'magnetar':['A_magnetar','B_magnetar'],'csm_wind':['A_csm_wind','B_csm_wind','H_csm_wind'],'csm_shell':['A_csm_shell','B_csm_shell'],'tde':['A_tde','B_tde','H_tde'],'ni_ord':['A_ni_ord','B_ni_ord']}
L0=float(np.mean([AN[r]['logz'] for r in R['ni']])); out=dict(lnZ_nickel=L0,models={},injected={},variants={},runs={})
PR=dict(csm_wind=['H_csm_wind','A_csm_wind'],tde=['H_tde']); rng=np.random.default_rng(5); W=[]; BM=[]
for k,rs in R.items():
    # reported posterior: equal-weight pool of the runs that agree; every run is listed under 'runs'
    pr=PR.get(k,rs); lz=[AN[x]['logz']-L0 for x in rs]; best=max(rs,key=lambda x:AN[x]['maxlogl']); JB=json.load(open(f'{O}fits/{best}.json'))
    Q=[a.load(x) for x in pr]; S={q:np.concatenate([x[0][q] for x in Q]) for q in Q[0][0]}; w=np.concatenate([x[1]/len(Q) for x in Q]); D=a.derived(S); beta,E,L=a.radio_need(S['z'],S['t0']); D.update(radio_beta=beta,radio_logE=np.log10(E),radio_logL=np.log10(L))
    if 'v_ej' in D: D['radio_speed_over_v_ej']=beta*2.998e5/D['v_ej']
    if k=='magnetar':
        tp=1.3e5*S['Bfield']**-2*S['Pspin']**2; Lsd=D['E_rot_1e51']*1e51/tp/(1+(61089.5-S['t0'])*86400/(1+S['z'])/tp)**2; D['log_spin_down_2026']=np.log10(Lsd); D['log_radio_over_spin_down']=np.log10(L*1e9*1.25*(1+S['z']))-np.log10(Lsd)
    pri={}
    for p in ('flat','host','hostN','photoz'):
        ww=w*np.interp(S['z'],m.ZG,m.zpdf(p)[0])/np.interp(S['z'],m.ZG,m.zpdf('flat')[0]); pri[p]=dict(dlnZ=float(np.log(ww.sum())),z=a.q(S['z'],ww),z95=a.q(S['z'],ww,(.025,.975)),par={q:a.q(D[q],ww) for q in D if q in('A_V','M_ej','v_ej','M_Ni','E_K_1e51','mcsm','radio_beta','radio_logE','P_ms','E_rot_1e51')})
    u=np.exp(-S['av']/1.5+S['av']/.5)*(.5*(1-np.exp(-6)))/(1.5*(1-np.exp(-2))); ww=w*u; pri['wide_AV']=dict(dlnZ=float(np.log(ww.sum())),z=a.q(S['z'],ww),z95=a.q(S['z'],ww,(.025,.975)))
    out['models'][k]=dict(runs=rs,posterior_runs=pr,dlnZ=[round(x,2) for x in lz],dlnZ_importance=round(IS[k]['logz']-L0,2) if k in IS else None,importance_ess=round(IS[k]['ess']) if k in IS else None,maxlogl=AN[best]['maxlogl'],chi2=JB['chi2_5pct'],best=JB['best'],posterior={q:a.q(v,w) for q,v in D.items()},z95=a.q(S['z'],w,(.025,.975)),priors=pri)
    if 'radio_speed_over_v_ej' in D: out['models'][k]['p_radio_faster_than_v_ej']=float(w[D['radio_speed_over_v_ej']>1].sum())
    i=rng.choice(len(w),1000,p=w/w.sum()); z=S['z'][i]; h=np.interp(z,m.ZG,m.zpdf('host')[0]); h/=h.mean()
    for j,ii in enumerate(i): W.append(dict(model=k,z=round(float(z[j]),4),w_host=round(float(h[j]),4),A_V=round(float(S['av'][ii]),3),**{q:float(f'{D[q][ii]:.4g}') for q in ('M_ej','v_ej','M_Ni','E_K_1e51') if q in D}))
    F=m.Fit('ni' if k=='ni_ord' else k,zprior='flat',tag='bm'+k); p=np.array([JB['best'][n] for n in F.names]); f,_=F.flux(p); v=F.e**2+(.05*f)**2
    off={b:float(np.sum((F.f-f)[F.bi==b]/v[F.bi==b])/(np.sum(1/v[F.bi==b])+sg**-2)) for b,sg in m.BASE.items()}; out['models'][k]['atlas_zero_level_uJy']=off
    for t,b,x,e,y in zip(F.t,F.b,F.f,F.e,f): BM.append([k,round(t,4),b,x,e,round(float(y+off.get(b,0)),4),round(float(y),4)])
for n,o in AN.items(): out['runs'][n]={q:o[q] for q in ('n','logz','logzerr','maxlogl','chi2')}|dict(z=o['par']['z'],A_V=o['par']['A_V'],ess=round(o['ess']))
for t in ('ni','csm_shell','tde'):
    q={k:AN[f'inj_{t}_{k}'] for k in ('ni','magnetar','csm_shell','csm_wind','tde') if f'inj_{t}_{k}' in AN}; out['injected'][t]={k:round(v['logz']-q['ni']['logz'],2) for k,v in q.items()}; out['injected'][t+'_dmaxlogl']={k:round(v['maxlogl']-q['ni']['maxlogl'],2) for k,v in q.items()}
for t in ('ztf','nog','zp','own'):
    q={k:AN[f'{t}_{k}'] for k in R if f'{t}_{k}' in AN}; out['variants'][t]={k:round(v['logz']-q['ni']['logz'],2) for k,v in q.items()}
out['tde_wide_limits']=dict(dlnZ=round(AN['W_tde']['logz']-L0,2),maxlogl=AN['W_tde']['maxlogl'],chi2=AN['W_tde']['chi2'],peak_search=json.load(open(O+'wide_tde.json')))
out['cut']={k:round(AN[f'C_{k}_cut']['logz']-L0,2) for k in ('ni','magnetar')}
json.dump(out,open(O+'summary.json','w'),indent=1)
K=list(dict.fromkeys(k for r in W for k in r)); w=csv.DictWriter(open(O+'samples.csv','w',newline=''),K); w.writeheader(); w.writerows(W)
w=csv.writer(open(O+'best_model.csv','w',newline='')); w.writerow(['model','mjd','band','flux','err','model_flux_with_zero_level','model_flux']); w.writerows(BM)
print(json.dumps({k:{q:v[q] for q in ('dlnZ','dlnZ_importance','chi2','maxlogl')} for k,v in out['models'].items()},indent=1)); print(out['injected'],out['variants'])

for k,v in out['models'].items(): print('\n',k,'z95',np.round(v['z95'],3),v.get('p_radio_faster_than_v_ej'),{q:[float(f'{x:.3g}') for x in y] for q,y in v['posterior'].items() if q!='t0'},'\n  ',{p:(round(x['dlnZ'],2),np.round(x['z'],3).tolist(),np.round(x['z95'],3).tolist()) for p,x in v['priors'].items()},v['atlas_zero_level_uJy'])
