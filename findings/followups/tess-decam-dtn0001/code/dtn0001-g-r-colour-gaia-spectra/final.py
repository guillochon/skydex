from calib import *
rng=np.random.default_rng(4)
def match(f,v):
    p=Table.read(f'phot_{f}.fits');s={int(a):i for i,a in enumerate(v['source_id'])}
    ix=np.array([s.get(int(a),-1) if a>0 else -1 for a in p['source_id']]);return p,ix
def decaps(p,f,b):
    """match photometry table to DECaPS DR2 stars by position"""
    from astropy.wcs import WCS;import phot,warnings
    from astropy.io import fits
    a,m,i,j,*_=phot.F[f];w=WCS(fits.open(f'raw/{a}.fits.fz')[i].header)
    T=Table.read('gao/data_external_decaps2_tap_static.csv');M=np.array(T[f'mean_mag_{b}'],float)
    ok=np.isfinite(M)&(M<25);x,y=w.all_world2pix(np.array(T['ra'])[ok],np.array(T['dec'])[ok],0)
    h=fits.open(f'raw/{a}.fits.fz')[i].data.shape;k=(x>0)&(y>0)&(x<h[1])&(y<h[0]);x,y,Mk=x[k],y[k],M[ok][k]
    d,ii=cKDTree(np.c_[x,y]).query(np.c_[np.nan_to_num(p['x'],nan=-9e3),np.nan_to_num(p['y'],nan=-9e3)]);return np.where(d<2,Mk[np.clip(ii,0,len(x)-1)],np.nan)
FL=('flux','flux_sky','ap06','ap08','ap11')
if __name__=='__main__':
    fr=dict(g18='g',r18='r',r13a='r',r13b='r',r19a='r',r19b='r',r19c='r')
    out={}
    for f,b in fr.items():
        v=cat({'8':'f18','3':'f13','9':'f19'}[f[2]]);p,ix=match(f,v);t=np.where(p['target'])[0][0]
        for n in FL:
            z=np.full(len(p),np.nan);col=z.copy();q=ix>=0
            with np.errstate(all='ignore'):
                z[q]=np.array(v[b])[ix[q]]+2.5*np.log10(np.array(p[n])[q]);col[q]=np.array(v['g']-v['r'])[ix[q]]
            G=np.array(p['G']);lo=15.0 if '19' not in f else 14.3
            u=q&(G>lo)&(G<17)&(np.array(p['peak'])<3e4)&np.isfinite(z)&np.isfinite(col)
            x=(np.array(p['x'])-p['x'][t])/500;y=(np.array(p['y'])-p['y'][t])/500
            A=np.c_[np.ones(len(z)),col-.8,x,y];P,g,r,sd=rclip(A[u],z[u],np.ones(u.sum()))
            # held-out: 10-fold
            idx=np.where(u)[0][g];fold=rng.integers(0,10,len(idx));ho=np.full(len(idx),np.nan)
            for k in range(10):
                tr=idx[fold!=k];te=fold==k;Pk=np.linalg.lstsq(A[tr],z[tr],rcond=None)[0];ho[te]=z[idx[te]]-A[idx[te]]@Pk
            bs=[np.linalg.lstsq(A[j],z[j],rcond=None)[0][0] for j in (rng.choice(idx,len(idx)) for _ in range(300))]
            m=P[0]-2.5*np.log10(p[n][t]);D=decaps(p,f,b);inst=-2.5*np.log10(np.clip(p[n],1,None));dz=D-inst
            near=np.hypot(x,y)<.85
            k=near&(D>16.5)&(D<20.5);dzp=np.nanmedian(dz[k]);dsd=1.4826*np.nanmedian(abs(dz[k]-dzp));kf=near&(abs(D-m)<.6);fa=np.nanmedian(dz[kf]);fsd=1.4826*np.nanmedian(abs(dz[kf]-fa))
            out[f,n]=(m,m-P[0]+dzp)
            print(f"{f} {n:8s} zpXP {P[0]:.3f}+-{np.std(bs):.3f} ct {P[1]:+.3f} heldout sd {1.4826*np.median(abs(ho)):.3f} med {np.median(ho):+.3f} n{len(idx)} | mag {m:.3f}+-{1.0857*p['eflux'][t]/p['flux'][t]:.3f} | DECaPS zp {dzp:.3f} (sd {dsd:.3f} n{np.isfinite(dz[k]).sum()}) faint(+-.6) {fa:.3f} sd {fsd:.3f} n{np.isfinite(dz[kf]).sum()} -> {m-P[0]+dzp:.3f} colterm-of-DECaPS",flush=True)
    for n in FL: print(n,'g-r XP %.3f  DECaPS %.3f'%tuple(np.array(out['g18',n])-np.array(out['r18',n])))
    p=Table.read('phot_Y18.fits');t=np.where(p['target'])[0][0]
    for n in FL:
        D=decaps(p,'Y18','y');x=np.hypot(p['x']-p['x'][t],p['y']-p['y'][t]);dz=D+2.5*np.log10(np.clip(p[n],1,None))
        k=(x<425)&(D>14.5)&(D<18.5);z=np.nanmedian(dz[k]);kf=(x<425)&(D>19.2)&(D<20.4);print('Y',n,'zp %.3f sd %.3f n%d Y=%.3f+-%.3f'%(z,1.4826*np.nanmedian(abs(dz[k]-z)),np.isfinite(dz[k]).sum(),z-2.5*np.log10(p[n][t]),1.0857*p['eflux'][t]/p['flux'][t]),'faint zp %.3f sd %.3f n%d'%(np.nanmedian(dz[kf]),1.4826*np.nanmedian(abs(dz[kf]-np.nanmedian(dz[kf]))),np.isfinite(dz[kf]).sum()),'fwhm',p.meta.get('FWHM'))
