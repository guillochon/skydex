"""WDJ1926-0034, 2010 to 2026. Run in this folder: uv run --with numpy,pandas python check_phases.py
Phase of maximum in each season of each survey, measured against the steady change fitted to ZTF 2018-2025 alone;
every whole-cycle count for the Pan-STARRS seasons; steady against changing rate; amplitude per band. Writes phases.csv and results.json."""
import itertools,json,os,numpy as np,pandas as pd
P0=os.path.join('..','..','..','..','code','wdj1926-0034')
if not os.path.exists(P0): P0='.'
T0=2459000.5;REF=lambda t:289.6310087*t+.5*.7473e-6*t*t;yr=lambda t:2020.4148+t/365.25;day=lambda y:(y-2020.4148)*365.25
def dm(b,g,floor):
    f=10**(-.4*g[0]);e=.921*f*np.hypot(g[1],floor);return f-np.average(f,weights=e**-2.),e
S={};E=pd.read_csv(P0+'/epochs.csv')
def norm(t,y,e,rescale):   # rescale errors to unit scatter about the ZTF-only ephemeris
    if rescale:
        k=REF(t)%1;X=np.array([np.cos(2*np.pi*k),np.sin(2*np.pi*k),np.ones(len(t))])/e;q=np.linalg.lstsq(X.T,y/e,rcond=None)[0];e=e*max(1,np.std(y/e-q@X))
    return t,y,e
for b,n in (('Gaia G','Gaia G'),('ZTF g','ZTF g'),('ZTF r','ZTF r')):
    g=E[E.band==b];y,e=dm(b,(g.dmag.values,g.err.values),.01);S[n]=norm(g.bjd_tdb.values-T0,y,e,b!='Gaia G')
A=pd.read_csv(P0+'/atlas.csv')
for b,g in A.groupby('filter'):
    y=g.flux_uJy.values/40.;e=np.hypot(g.err_uJy.values,5)/40.
    for k in g.block.unique(): m=(g.block==k).values;y[m]-=np.average(y[m],weights=e[m]**-2.)
    S['ATLAS '+b]=norm(g.bjd_tdb.values-T0,y,e,True)
P=pd.read_csv('ps1_epochs.csv');P=P[(P.fwhm<1.7)&(P.star_scatter<.05)&(P.err<.15)]
for b,g in P.groupby('band'):
    y,e=dm(b,((g.mag-g.mag.median()).values,np.hypot(g.err,g.star_scatter).values),.02);S['PS1 '+b]=(g.bjd_tdb.values-T0,y,e)
Z=pd.read_csv('ztf_forced_2024_2026.csv');Z=Z[(Z.bjd_tdb>2460969.7)&(abs(Z.rel_flux-1)<1)]
for (b,f),g in Z.groupby(['band','field']): S[f'new {b} {f}']=(g.bjd_tdb.values-T0,g.rel_flux.values,np.hypot(g.err,.03).values)
def seg(keys,a,b):
    G=np.zeros((2,2));v=np.zeros(2);n=0;c0=0;tw=[];ww=[]
    for k in keys:
        t,y,e=S[k];m=(t>=a)&(t<b)
        if m.sum()<2: continue
        t,y,w=t[m],y[m],e[m]**-2.;X=np.array([np.cos(2*np.pi*REF(t)),np.sin(2*np.pi*REF(t))]);X=X-(X@w/w.sum())[:,None];y=y-w@y/w.sum();G+=(X*w)@X.T;v+=(X*w)@y;n+=m.sum();c0+=w@y**2;tw+=[*t];ww+=[*w]
    if n<4: return None
    c=np.linalg.solve(G,v);a=np.hypot(*c);C=np.linalg.inv(G)*max(1,(c0-v@c)/max(1,n-4));u=np.array([-c[1],c[0]])/a
    return dict(year=yr(np.average(tw,weights=ww)),n=int(n),semi_amp=a,phase=np.arctan2(c[1],c[0])/2/np.pi,err=np.sqrt(u@C@u)/a/2/np.pi)
R=[]
def add(nm,edges):
    for a,b in edges:
        r=seg([k for k in S if k.startswith(nm)],day(a),day(b))
        if r and r['err']<.09: R.append(dict(survey=nm.strip(),**r))
add('PS1',[(y,y+1) for y in range(2010,2014)]);add('Gaia',[(2014.6,2015.2),(2015.2,2016.6),(2016.6,2017.5),(2017.5,2018.3),(2018.3,2018.75),(2018.75,2019.3),(2019.3,2020.5)])
add('ATLAS',[(y,y+1) for y in range(2015,2027)]);add('ZTF',[(y,y+1) for y in range(2018,2026)]);add('new',[(2025.8,2026.8)])
D=pd.DataFrame(R).replace('new','ZTF 2026').sort_values('year').reset_index(drop=True)
x=(D.year.values-2020.4148)*.36525;p=D.phase.values;e=np.hypot(D.err,.01).values;base=np.where((D.year>2017.4)&(p>.25),p-1,p);early=np.where(D.year<2014.5)[0]
def best(ph,o):
    X=np.vander(x,o+1);B=(1e9,)
    for j in np.r_[0,np.geomspace(.003,.6,60)]:
        W=1/(e*e+j*j);q=np.linalg.solve((X.T*W)@X,(X.T*W)@ph);r=ph-X@q;L=(r*r*W+np.log(2*np.pi/W)).sum()+(o+2)*np.log(len(x))
        if L<B[0]: B=(L,j,q,r,2*np.sqrt(np.linalg.inv((X.T*W)@X)[o-2,o-2]))
    return B
out={}
for o,nm in ((2,'steady'),(3,'changing')):
    T=[]
    for k in itertools.product(range(-3,5),repeat=len(early)):
        ph=base.copy();ph[early]+=np.array(k);T.append((*best(ph,o),k))
    T.sort(key=lambda t:t[0]);L,j,q,r,s,k=T[0];fd=(.7473-2*q[o-2])*1e-6
    out[nm]=dict(BIC=L,extra_scatter_cycles=j,cycle_counts=list(map(int,k)),next_best_count_dBIC=T[1][0]-L,fdot_c_per_d2=fd,fdot_err=s*1e-6,Pdot=-fd/289.631**2,rms_cycles=r.std(),max_cycles=abs(r).max())
    if o==3: out[nm]['fddot_c_per_d3']=-6e-9*q[0]
    else: D['phase_counted']=base;D.loc[early,'phase_counted']+=np.array(k)
    print(nm,{a:(round(b,14) if isinstance(b,float) else b) for a,b in out[nm].items()})
out['dBIC_steady_minus_changing']=out['steady']['BIC']-out['changing']['BIC'];print('BIC difference',round(out['dBIC_steady_minus_changing'],1))
D.round(4).to_csv('phases.csv',index=False);print(D.round(3).to_string());json.dump(out,open('results.json','w'),indent=1,default=float)
