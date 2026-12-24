"""Offsets of the measured stars from their own Gaia tracks."""
import numpy as np,pandas as pd
RA0,DE0=223.523782828,32.578276641;TID=1289291943235160448
g=pd.read_csv('field_stars.csv',usecols=['source_id','ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','bp_rp','ruwe'])
for c in g.columns[1:]:g[c]=pd.to_numeric(g[c],errors='coerce')
g=g.rename(columns={'phot_g_mean_mag':'G'}).set_index('source_id');cd=np.cos(np.radians(DE0))
def sun(t):
    n=(t-2000)*365.25;L=np.radians(280.46+.9856474*n);G=np.radians(357.528+.9856003*n);lam=L+np.radians(1.915*np.sin(G)+.02*np.sin(2*G));R=1.00014-.01671*np.cos(G);ep=np.radians(23.439);return -R*np.cos(lam),-R*np.sin(lam)*np.cos(ep),-R*np.sin(lam)*np.sin(ep)
def pfac(t):
    x,y,z=sun(t);a,d=np.radians(RA0),np.radians(DE0);return x*np.sin(a)-y*np.cos(a),x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-z*np.cos(d)
def prep(df):
    """offsets (mas) from each star's own Gaia five-parameter track; the target has no parallax or motion removed"""
    q=g.loc[df.source_id];t=df.t.values;pa,pd_=pfac(t);dt=t-2017.5;P=q.parallax.fillna(.3).values;k=(df.source_id.values!=TID)*1.
    df=df.assign(dx=(df.ra.values-q.ra.values)*np.cos(np.radians(q.dec.values))*3.6e6-k*(q.pmra.values*dt+P*pa),dy=(df.dec.values-q.dec.values)*3.6e6-k*(q.pmdec.values*dt+P*pd_),G=q.G.values,col=q.bp_rp.values,ruwe=q.ruwe.values,X=(q.ra.values-RA0)*cd*60,Y=(q.dec.values-DE0)*60);return df[np.isfinite(df.dx+df.dy)]
def prep2(d,lo):
    e=prep(d);dt=abs(e.t-2017.5);e['pe']=.07*10**(.4*(e.G-19))*dt;e['s0']=np.sqrt((e.ex**2+e.ey**2)/2+e.pe**2+2.5**2);e['ok']=(e.ruwe<1.2)&e.G.between(lo,20.4);return e.drop_duplicates('source_id',keep=False).reset_index(drop=True)
