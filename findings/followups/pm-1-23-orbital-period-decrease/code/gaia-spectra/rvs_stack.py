"""RVS: shift all visits for a trial orbital speed, stack, and compare with scrambled phases. Arg: line width (km/s). Writes rvs_scan_<width>.csv."""
import sys; from common import *; from scipy.ndimage import gaussian_filter1d
T=read('EPOCH_SPECTRUM_RVS'); p=phase(bjd(T['obs_time_rv'])); t=bjd(T['obs_time_rv']); w=np.linspace(8460,8700,961); c=299792.458; lw=np.log(w); k=(w>8482)&(w<8698); g=np.arange(np.log(8486),np.log(8694),2.5e-5); Y=[];W=[]
for r in T:
    f,e=arr(r['flux']),arr(r['flux_error']); ok=np.isfinite(f)&np.isfinite(e)&(e>0)&k; n=np.polyval(np.polyfit(w[ok]-8590,f[ok],2,w=1/e[ok]),w-8590); Y.append(np.where(ok,f/n-1,0)); W.append(np.where(ok,(n/e)**2,0))
sv=float(sys.argv[1]); sg=sv/c/2.5e-5; G=np.exp(-.5*(np.arange(-4*int(sg),4*int(sg)+1)/sg)**2); G=(G/G.sum())**2; Ks=np.arange(-400,401,20); rng=np.random.default_rng(11)
def stack(ph,K,use=slice(None)):
    num=den=0
    for y,v,a in list(zip(Y,W,ph))[use] if isinstance(use,slice) else [(Y[i],W[i],ph[i]) for i in use]: s=lw-K*np.sin(2*np.pi*a)/c; num=num+np.interp(g,s,y*v); den=den+np.interp(g,s,v)
    r=gaussian_filter1d(num,sg)/np.sqrt(np.maximum(np.convolve(den,G,'same'),1e-9))/np.sqrt(np.median(np.diff(lw))/2.5e-5); return r-np.median(r)
st=lambda ph,K,use=slice(None):np.mean(stack(ph,K,use)**2)
S=np.array([st(p,K) for K in Ks]); N=np.array([[st(q,K) for K in Ks] for q in [rng.permutation(p) for _ in range(200)]]); j=S.argmax(); i8=list(Ks).index(280)
r=stack(p,280); print(f'width {sv:.0f}: visits {len(p)}, phase 0-0.4 {(p<.4).sum()}; best K {Ks[j]:+d}, power {S[j]:.2f}; scrambles as strong at the same K {(N[:,j]>=S[j]).mean():.3f}, at any K {(N.max(1)>=S[j]).mean():.3f}; at K=280 {(N[:,i8]>=S[i8]).mean():.3f}; strongest emission at K=280: {np.exp(g[r.argmax()]):.1f} A')
sh=np.arange(0,1,.05); print('   best phase shift at K=280: %.2f'%sh[np.argmax([st((p+a)%1,280) for a in sh])]); 
for n,s in(('phase<0.5',p<.5),('phase>0.5',p>=.5)): d=[st(p,K,list(np.where(s)[0])) for K in Ks]; print('  ',n,s.sum(),'visits, best K',Ks[np.argmax(d)])
pd.DataFrame(dict(K_kms=Ks,power=S,scrambled_median=np.median(N,0),scrambled_95=np.percentile(N,95,0))).round(3).to_csv(os.path.join(H,f'rvs_scan_{sv:.0f}.csv'),index=False)
