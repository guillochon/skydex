"""Tie each image to nearby Gaia DR4 stars; same reduction for the target and for control stars."""
import glob,sys,numpy as np,pandas as pd
RA0,DE0=115.38523625127394,-25.04877539685749;TID=5614271989676116352;NEI=None
g=pd.read_csv('field.csv',usecols=['source_id','ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','bp_rp','ruwe','tentative_parallax_bias'])
for c in g.columns[1:]:g[c]=pd.to_numeric(g[c],errors='coerce')
g=g.rename(columns={'phot_g_mean_mag':'G'}).set_index('source_id');cd=np.cos(np.radians(DE0))
def sun(t):
    n=(t-2000)*365.25;L=np.radians(280.46+.9856474*n);G=np.radians(357.528+.9856003*n);lam=L+np.radians(1.915*np.sin(G)+.02*np.sin(2*G));R=1.00014-.01671*np.cos(G);ep=np.radians(23.439);return -R*np.cos(lam),-R*np.sin(lam)*np.cos(ep),-R*np.sin(lam)*np.sin(ep)
def pfac(t):
    x,y,z=sun(t);a,d=np.radians(RA0),np.radians(DE0);return x*np.sin(a)-y*np.cos(a),x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-z*np.cos(d)
def zen(mjd,lat,lon):
    gm=np.radians((280.46061837+360.98564736629*(mjd-51544.5)+lon)%360);H=gm-np.radians(RA0);p,d=np.radians(lat),np.radians(DE0);cz=np.sin(p)*np.sin(d)+np.cos(p)*np.cos(d)*np.cos(H);return -np.cos(p)*np.sin(H)/cz,(np.sin(p)*np.cos(d)-np.cos(p)*np.sin(d)*np.cos(H))/cz
def prep(df):
    """offsets (mas) from each star's own Gaia five-parameter track; the target has no parallax or motion removed"""
    q=g.loc[df.source_id];t=df.t.values;pa,pd_=pfac(t);dt=t-2017.5;P=q.parallax.fillna(.3).values;k=(df.source_id.values!=TID)*1.
    df=df.assign(dx=(df.ra.values-q.ra.values)*np.cos(np.radians(q.dec.values))*3.6e6-k*(q.pmra.values*dt+P*pa),dy=(df.dec.values-q.dec.values)*3.6e6-k*(q.pmdec.values*dt+P*pd_),G=q.G.values,col=q.bp_rp.values,ruwe=q.ruwe.values,X=(q.ra.values-RA0)*cd*60,Y=(q.dec.values-DE0)*60);return df[np.isfinite(df.dx+df.dy)]
clean=lambda e:(e.ruwe<1.25)&e.G.between(14.8,19)
def tie(e,stars,rad=2.6,scl=1.3,col=True):
    """local affine + colour term fit around each star"""
    e=e.drop_duplicates('source_id',keep=False).reset_index(drop=True);out=[];R=clean(e).values;s0=np.hypot(np.hypot(e.ex,e.ey)/1.41,6);ids=e.source_id.values;c0=np.where(np.isfinite(e.col),e.col,1.4)-1.5
    D=e[['dx','dy']].values
    for st in stars:
        j=np.flatnonzero(ids==st)
        if not len(j):continue
        j=j[0];X,Y=e.X.values-e.X[j],e.Y.values-e.Y[j];r=np.hypot(X,Y);m=R&(r<rad)&(r>0);A=np.column_stack([np.ones(len(e)),X,Y]+([c0-c0[j]] if col else []))
        for _ in range(6):
            if m.sum()<14:break
            W=np.exp(-.5*(r/scl)**2)**.5/s0;c=np.linalg.lstsq(A[m]*W.values[m,None],D[m]*W.values[m,None],rcond=None)[0];z=D-A@c;rr=np.hypot(*z.T)/s0.values;f=np.median(rr[m])/1.18;m2=R&(r<rad)&(r>0)&(rr<3.3*max(f,.4))
            if (m2==m).all():break
            m=m2
        if m.sum()<14:continue
        out.append((st,z[j,0],z[j,1],s0[j],f,m.sum()))
    return out
def controls(n=60,rad=3.3):
    q=g[(np.hypot((g.ra-RA0)*cd,g.dec-DE0)*60<rad)&g.G.between(17.5,18.9)&(g.ruwe<1.15)&g.bp_rp.between(1.1,2.0)];return list(q.index)
if __name__=='__main__':
    C=controls();print('controls',len(C));rows=[]
    for f in glob.glob('meas/*.csv'):
        d=pd.read_csv(f)
        if len(d)<50:continue
        i=d.img[0];sv='decam' if i.startswith('c4d') else 'vphas' if 'VPHAS' in i else 'vvvx'
        if i.endswith('_g_v2'):continue
        lat,lon=(-30.17,-70.81) if sv=='decam' else (-24.62,-70.40);zx,zy=zen(d.mjd[0],lat,lon)
        for r in tie(prep(d),[TID]+C,col=sv!='vvvx'):rows.append((sv,i,str(d.filt[0])[:6].strip(),d.t[0],d.fwhm[0],zx,zy)+r)
    R=pd.DataFrame(rows,columns='sv img band t fwhm zx zy star x y s f n'.split());R.to_csv('tied_images.csv',index=False)
    c=R[R.star!=TID];q=c.groupby(['sv','img']).agg(t=('t','first'),band=('band','first'),fwhm=('fwhm','first'),n=('x','size'),mx=('x','median'),my=('y','median'),sx=('x',lambda v:1.48*np.median(abs(v-v.median()))),sy=('y',lambda v:1.48*np.median(abs(v-v.median()))));T=R[R.star==TID].set_index('img')[['x','y']];print(q.join(T,on='img').sort_values('t').round(2).to_string())
