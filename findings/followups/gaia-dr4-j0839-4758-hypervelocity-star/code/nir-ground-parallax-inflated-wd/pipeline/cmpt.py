"""Compare J0839 colours with real halo/disc/WD stars, each reddened by free A_V (Wang & Chen 2019 coefficients)."""
import csv,numpy as np
from comb import mag,er,gm,bprp,i,nn,TID,g
# A_X/A_V ; Gaia bands vary with colour -> small quadratic handled by testing a +-6% change below
def fl(x):
    try:return float(x)
    except:return np.nan
def load(f):
    R=list(csv.DictReader(open(f)));k=lambda n:np.array([fl(r[n]) for r in R]);return {n:k(n) for n in('gm','bp','rp','j_m','h_m','ks_m','parallax','parallax_error','pm','j_msigcom','h_msigcom','ks_msigcom')}
tg=dict(G=gm[i],BR=bprp[i],J=mag['J'][i],H=mag['H'][i],K=mag['Ks'][i])
eBR=0.09
def chi(s,R=dict(G=.789,BP=1.002,RP=.589,J=.243,H=.131,K=.078),avs=np.linspace(0,2.2,45),off=(0,0,0)):
    br=s['bp']-s['rp'];out=np.full(len(br),9e9);av=np.zeros(len(br))
    for a in avs:
        # colour dependence of Gaia extinction for red stars
        kG=R['G']-.06*(br-.8);kBR=(R['BP']-R['RP'])-.04*(br-.8)
        c=((br+a*kBR-tg['BR'])/eBR)**2
        for n,m,e in(('J','j_m',er['J'][i]),('H','h_m',er['H'][i]),('K','ks_m',er['Ks'][i])):
            c=c+((s['gm']-s[m]+a*(kG-R[n])-(tg['G']-tg[n]))**2)/(e**2+.03**2+np.nan_to_num(s[m+'sigcom'] if 0 else s[m[:-1]+'msigcom'],nan=.03)**2)
        k=c<out;out[k]=c[k];av[k]=a
    return out,av
if __name__=='__main__':
    print(tg)
    for f in('disc','halo','wd'):
        s=load(f't_{f}.csv');MG=s['gm']+5*np.log10(s['parallax']/100);k=np.isfinite(MG)&(s['bp']-s['rp']>.3)
        if f!='wd':k&=(MG>3.0)
        s={n:v[k] for n,v in s.items()};MG=MG[k];c,a=chi(s);o=np.argsort(c)[:6];print(f,len(c),'min chi2 %.1f 1pct %.1f median %.1f frac<9.5: %.4f'%(c.min(),np.percentile(c,1),np.median(c),(c<9.5).mean()))
        for j in o:print('   chi2 %.1f Av %.2f bprp %.2f G-J %.2f G-K %.2f MG %.1f e %.2f'%(c[j],a[j],s['bp'][j]-s['rp'][j],s['gm'][j]-s['j_m'][j],s['gm'][j]-s['ks_m'][j],MG[j],s['ks_msigcom'][j]))
