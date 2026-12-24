"""BP/RP: how the shape of the spectrum changes when the star dims. Writes line_response.csv and figure.png."""
import warnings; warnings.simplefilter('ignore')
from common import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=dispersion(); X=read('EPOCH_SPECTRUM_XP'); U=np.arange(8,54,.5); GR={}
def wl(b,l): k=D[b+'_pwl'].notna(); return float(np.interp(l,D.wl_nm[k],D[b+'_pwl'][k]))
for b in('bp','rp'):
    Y=[]
    for r in X:
        f,u=arr(r[b+'_flux']),arr(r[b+'_pseudo_wavelength']); f[[int(x) for x in str(r[b+'_masked_samples']).strip('[]').split()]]=np.nan; ok=np.isfinite(f); Y.append(np.interp(U,u[ok],f[ok]) if ok.sum()>50 else U*np.nan)
    t=bjd(X[b+'_obs_time']); p=phase(t); Y=np.array(Y); k=np.isfinite(Y).all(1)&np.isfinite(p); GR[b]=(Y[k],p[k],t[k])
def change(b,Y=None,sub=None,q=None):
    """regress each normalised sample on z = 1/continuum - 1 and time; returns fractional change per unit z"""
    y,p,t=GR[b]; y=y if Y is None else Y; p=p if q is None else q; i=np.arange(len(p)) if sub is None else sub
    N=y[i]/y[i].sum(1)[:,None]; z=1/continuum(b,p[i])-1; A=np.c_[np.ones_like(z),z,(t[i]-t[i].mean())/500]; W=np.ones(N.shape)
    for _ in range(3):
        C=np.array([np.linalg.lstsq(A*w[:,None],n*w,rcond=None)[0] for n,w in zip(N.T,W.T)]).T; r=N-A@C; W=(abs(r)<4*1.4826*np.median(abs(r),0)).astype(float)
    return C[1]/C[0]
nm=lambda b,l:10/abs(wl(b,l+.5)-wl(b,l-.5))   # Angstrom per sample
def area(b,d,l,lo,hi,sg=None):
    k=(U>=lo)&(U<=hi); x=U[k]-wl(b,l)
    def fit(s): A=np.c_[np.exp(-.5*(x/s)**2),np.ones_like(x),x,x*x]; c=np.linalg.lstsq(A,d[k],rcond=None)[0]; return c[0],((d[k]-A@c)**2).sum()
    if sg is None: g=np.arange(.8,2.6,.1); sg=g[np.argmin([fit(s)[1] for s in g])]
    return fit(sg)[0]*sg*np.sqrt(2*np.pi)*nm(b,l),sg
C={'He II 4686 + C III 4650':('bp',467.2,20,34.5,54.3),'H-alpha':('rp',656.3,13.5,24,45.)}   # band, nm, fit window (samples), strength in VLT spectra (A)
if __name__=='__main__':
    fig,ax=plt.subplots(2,1,figsize=(8,7.5),constrained_layout=True); rng=np.random.default_rng(4); out=[]
    for a,(n,(b,l,lo,hi,Wv)) in zip(ax,C.items()):
        y,p,t=GR[b]; d=change(b); A0,sg=area(b,d,l,lo,hi); I=np.arange(len(p)); B=np.array([change(b,sub=rng.choice(I,len(I))) for _ in range(200)]); eb=np.std([area(b,x,l,lo,hi,sg)[0] for x in B]); sc=np.array([area(b,change(b,q=rng.permutation(p)),l,lo,hi,sg)[0] for _ in range(300)])
        out.append((n,'all visits',len(p),A0,eb,A0/Wv,eb/Wv)); print(out[-1],'scrambled: sd %.1f A, largest %.1f A, as large %d of 300'%(sc.std(),abs(sc).max(),(abs(sc)>=abs(A0)).sum()))
        out+= [(n,'scrambled phases, sd',len(p),0,sc.std(),0,sc.std()/Wv),(n,'scrambled phases, largest',len(p),abs(sc).max(),0,abs(sc).max()/Wv,0)]
        for tag,s in(('deeper-dip half',(p<.25)|(p>=.75)),('shallower-dip half',(p>=.25)&(p<.75))):
            J=np.where(s)[0]; x=area(b,change(b,sub=J),l,lo,hi,sg)[0]; e=np.std([area(b,change(b,sub=rng.choice(J,len(J))),l,lo,hi,sg)[0] for _ in range(100)]); out.append((n,tag,len(J),x,e,x/Wv,e/Wv))
        prof=np.exp(-.5*((U-wl(b,l))/sg)**2)/(sg*np.sqrt(2*np.pi))
        for f in(0,.5,1.,1.5):
            o=[]
            for _ in range(30): q=rng.permutation(p); o.append(area(b,change(b,Y=y*(1+f*Wv/nm(b,l)*prof[None]*(1/continuum(b,q)-1)[:,None]),q=q),l,lo,hi,sg)[0])
            out.append((n,f'injected ratio {f}',len(p),np.mean(o),np.std(o),np.mean(o)/Wv,np.std(o)/Wv))
        T=D[D[b+'_pwl'].notna()].sort_values(b+'_pwl'); lam=np.interp(U,T[b+'_pwl'],T.wl_nm); e=B.std(0); s=(lam>(400 if b=='bp' else 640))&(lam<(620 if b=='bp' else 900))
        a.fill_between(lam[s],30*(d-e)[s],30*(d+e)[s],color='#93c5fd',alpha=.6,lw=0); a.plot(lam[s],30*d[s],color='#1d4ed8'); a.axhline(0,color='#999',lw=.6); a.axvline(l,color='#b45309',lw=1,ls='--'); a.text(l,a.get_ylim()[1]*.92,' '+n,color='#b45309'); a.set(xlabel='Wavelength (nm)',ylabel='Change in shape when the star\nis 30% fainter (%)'); a.spines[['top','right']].set_visible(False)
    ax[0].set_title('PM 1-23, Gaia DR4: how the spectrum changes when the star dims'); fig.savefig(os.path.join(H,'data','figure.png'),dpi=100)
    pd.DataFrame(out,columns='feature,case,visits,change_A,err_A,ratio,ratio_err'.split(',')).round(3).to_csv(os.path.join(H,'line_response.csv'),index=False)
