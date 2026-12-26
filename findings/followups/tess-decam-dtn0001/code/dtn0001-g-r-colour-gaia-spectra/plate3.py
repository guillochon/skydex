"""Filter check only: which mix m = g - k(g-r) best ranks plate flux; and size of a plate-colour error."""
exec(open('plate2.py').read().split("    m=S[:,b]")[0].replace("rng=","res={}\nrng=")+"    res[n]=(F-F0,sig,fc-F0)\n")
from scipy.stats import spearmanr
g,r=S[:,3],S[:,4]
for n in res:
    F,s,ft=res[n];q=iso&(F>4*s)&(g-r>-.5)&(g-r<1.8)&(r>15)&np.isfinite(F);ks=np.arange(-1,2.6,.1);c=[-spearmanr(F[q],g[q]-k*(g-r)[q])[0] for k in ks];j=int(np.argmax(c))
    idx=np.where(q)[0];bs=[]
    for _ in range(300):
        i=rng.choice(idx,len(idx));bs.append(ks[int(np.argmax([-spearmanr(F[i],g[i]-k*(g-r)[i])[0] for k in ks]))])
    print(n,'n%d best k %.1f (68%% %.1f..%.1f; 0 = g-like, 1 = r-like) rho %.3f'%(q.sum(),ks[j],*np.percentile(bs,[16,84]),c[j]),'target S/N %.1f'%(ft/s))
a,b=res['red'],res['blue'];print('plate colour error %.2f mag'%(1.0857*np.hypot(a[1]/a[2],b[1]/b[2])))
