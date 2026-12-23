"""Own tie of PS1 and ZTF single-exposure positions to Gaia DR4; same reduction for target and controls."""
import numpy as np,pandas as pd,glob,sys
RA0,DE0=330.62769619431384,77.02469096991967;TID=2283891946759932032
g=pd.read_csv('field.csv');cd=np.cos(np.radians(DE0))
for c in('pmra','pmdec','parallax','ra','dec','bp_rp','phot_g_mean_mag','ruwe'):g[c]=pd.to_numeric(g[c],errors='coerce')
g=g[np.isfinite(g.pmra)].reset_index(drop=True)
def sun(t):  # t jyear -> barycentric earth position (AU, equatorial), low precision
    n=(t-2000)*365.25;L=np.radians(280.46+.9856474*n);G=np.radians(357.528+.9856003*n);lam=L+np.radians(1.915*np.sin(G)+.02*np.sin(2*G));R=1.00014-.01671*np.cos(G);ep=np.radians(23.439)
    return -R*np.cos(lam),-R*np.sin(lam)*np.cos(ep),-R*np.sin(lam)*np.sin(ep)
def pfac(t):
    x,y,z=sun(t);a,d=np.radians(RA0),np.radians(DE0)
    return x*np.sin(a)-y*np.cos(a),x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-z*np.cos(d)
def zen(mjd,lat,lon):  # direction to zenith (east,north)*tan z
    gm=np.radians((280.46061837+360.98564736629*(mjd-51544.5)+lon)%360);H=gm-np.radians(RA0);p,d=np.radians(lat),np.radians(DE0)
    cz=np.sin(p)*np.sin(d)+np.cos(p)*np.cos(d)*np.cos(H);e=-np.cos(p)*np.sin(H);n=np.sin(p)*np.cos(d)-np.cos(p)*np.sin(d)*np.cos(H);return e/cz,n/cz
def match(df,t):
    # match to Gaia positions at epoch
    from scipy.spatial import cKDTree
    X=np.column_stack([(g.ra-RA0)*cd*3600,(g.dec-DE0)*3600]);T=cKDTree(X)
    x=np.column_stack([(df.ra-RA0)*cd*3600,(df.dec-DE0)*3600]);d,i=T.query(x);ok=d<.6;df=df[ok].copy();df['gi']=i[ok];tt=t[ok]
    q=g.iloc[df.gi.values];pa,pd_=pfac(tt);dt=tt-2017.5
    # small-angle: use exact cos(dec) of each star for RA offset
    df['dx']=((df.ra.values-q.ra.values)*np.cos(np.radians(q.dec.values))*3.6e6)-q.pmra.values*dt-q.parallax.values*pa
    df['dy']=(df.dec.values-q.dec.values)*3.6e6-q.pmdec.values*dt-q.parallax.values*pd_
    df['X']=X[df.gi.values,0]/200;df['Y']=X[df.gi.values,1]/200;df['t']=tt;return df
def tie(df,stars,key,rad=1.2,minref=15):
    """per exposure: residual of each wanted star against a local affine fit to clean Gaia stars."""
    out=[];ref_ok=((g.ruwe<1.25)&(g.phot_g_mean_mag.between(15,19.3))&(g.parallax.notna())).values
    for k,e in df.groupby(key):
        gi=e.gi.values;R=ref_ok[gi];G_=g.phot_g_mean_mag.values[gi]
        s=np.hypot(12,10**(.33*(G_-17.5))*35)
        A=np.column_stack([np.ones(len(e)),e.X,e.Y]);dx,dy=e.dx.values,e.dy.values
        for st in stars:
            j=np.flatnonzero(gi==st)
            if len(j)!=1:continue
            j=j[0];r=np.hypot(A[:,1]-A[j,1],A[:,2]-A[j,2]);m=R&(gi!=st)&(r<rad)&(r>0)
            for _ in range(4):
                if m.sum()<minref:break
                W=np.sqrt(np.exp(-(r/.7)**2))/s;c=np.linalg.lstsq(A[m]*W[m,None],np.column_stack([dx,dy])[m]*W[m,None],rcond=None)[0]
                z=np.column_stack([dx,dy])-A@c;rr=np.hypot(z[:,0],z[:,1])/s;f=np.median(rr[m])/1.18;m2=R&(gi!=st)&(r<rad)&(rr<3.5*max(f,.3))
                if (m2==m).all():break
                m=m2
            if m.sum()<minref:continue
            zz=z[j];out.append((st,k,e.t.values[j],zz[0],zz[1],s[j]*max(f,.5),m.sum(),e.band.values[j],e.zx.values[j],e.zy.values[j]))
    return pd.DataFrame(out,columns='star exp t x y s nref band zx zy'.split())
t=g[g.source_id==TID].iloc[0];d=np.hypot((g.ra-RA0)*cd,g.dec-DE0)*3600
C=g[(d<170)&(d>3)&(abs(g.phot_g_mean_mag-t.phot_g_mean_mag)<.8)&(abs(g.bp_rp-t.bp_rp)<.45)&(g.ruwe<1.2)]
tgt=int(np.flatnonzero(g.source_id==TID)[0]);stars=[tgt]+list(C.index)
if __name__=='__main__':
    print('controls',len(C));which=sys.argv[1]
    if which=='ps1':
        p=pd.read_csv('ps1_det.csv');p=p[p.psfQfPerfect>.9];p['band']=p.filterID;p['key']=p.imageID;t_=2000+(p.obsTime.values-51544.5)/365.25;zx,zy=zen(p.obsTime.values,20.707,-156.256)
    else:
        F=[pd.read_csv(f,usecols=['oid','expid','mjd','mag','catflags','filtercode','ra','dec','chi','field','ccdid','qid']) for f in glob.glob('ztf_[gr]_?.csv')]
        p=pd.concat(F).drop_duplicates(['oid','expid']);p=p[p.catflags==0];p['band']=p.filtercode;p['key']=p.expid.astype(str)+'_'+p.ccdid.astype(str)+'_'+p.qid.astype(str);t_=2000+(p.mjd.values-51544.5)/365.25;zx,zy=zen(p.mjd.values,33.356,-116.865)
    p['zx'],p['zy']=zx,zy;p=p.reset_index(drop=True);m=match(p,t_).drop_duplicates(['key','gi'],keep=False)
    if which!='ps1' :
        keep=m.groupby('key').gi.transform('size')>=25;m=m[keep&m.key.isin(m.key[m.gi==tgt])]
    print(which,len(m),m.key.nunique());stars_=stars if which=='ps1' else stars[:13]
    if which!='ps1':
        b=int(sys.argv[2]);ks=np.array(sorted(m.key.unique()));m=m[m.key.isin(ks[b::3])];which+=str(b)
    r=tie(m,stars_,'key');r.to_csv(f'tied_{which}.csv',index=False)
    for st in stars_[:13]:
        q=r[r.star==st]
        if len(q)<5:continue
        print(g.source_id[st],g.phot_g_mean_mag[st].round(2),len(q),'rms',q.x.std().round(1),q.y.std().round(1),'err',q.s.median().round(1),'mean',q.x.mean().round(1),q.y.mean().round(1))
