import numpy as np
from astropy.table import Table,vstack
g=[];r=[]
for s in range(3): g.append(Table.read(f'inj_g18_{s}.fits'));r.append(Table.read(f'inj_r18_{s}.fits'))
g=vstack(g,metadata_conflicts='silent');r=vstack(r,metadata_conflicts='silent')
for t in(g,r):
    for c in t.colnames:
        if hasattr(t[c],'filled'): t[c]=t[c].filled(np.nan) if t[c].dtype.kind=='f' else t[c].filled(0)
ok=(g['dinj']<2.5)&(r['dinj']<2.5);print('n',len(g),'recovered both',ok.sum())
# per-estimator aperture corrections: difference of zero points relative to PSF (from the XP fits)
zg=dict(flux=30.128,flux_sky=30.127,ap06=29.550,ap08=29.810,ap11=29.987);zr=dict(flux=29.090,flux_sky=29.090,ap06=28.524,ap08=28.774,ap11=28.940)
obs=dict(flux=(21.297,20.494),flux_sky=(21.275,20.443),ap06=(21.271,20.444),ap08=(21.284,20.432),ap11=(21.291,20.420))
rs=lambda v:1.4826*np.median(abs(v-np.median(v)))
D={}
for n in zg:
    with np.errstate(all='ignore'): a=zg[n]-2.5*np.log10(np.array(g[n]))[ok]-21.28;b=zr[n]-2.5*np.log10(np.array(r[n]))[ok]-20.45
    k=np.isfinite(a+b);a,b=a[k],b[k];c=a-b;D[n]=(a,b)
    og,orr=obs[n];print(f"{n:8s} g bias {np.median(a):+.3f} sd {rs(a):.3f} | r bias {np.median(b):+.3f} sd {rs(b):.3f} | g-r bias {np.median(c):+.3f}+-{rs(c)/np.sqrt(len(c))*1.25:.3f} sd {rs(c):.3f} p16-84 {np.diff(np.percentile(c,[16,84]))[0]/2:.3f} || corrected g {og-np.median(a):.3f} r {orr-np.median(b):.3f} g-r {og-orr-np.median(c):.3f}")
