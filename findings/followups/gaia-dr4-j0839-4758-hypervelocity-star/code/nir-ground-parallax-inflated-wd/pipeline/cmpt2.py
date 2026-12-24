"""As cmpt.py but A_V tied to the sightline dust curve at each template's own distance (from its M_G and the target's G)."""
from cmpt import *
R=dict(G=.789,BP=1.002,RP=.589,J=.243,H=.131,K=.078)
DK=np.log10([.35,.65,1.0,1.5,2.15,3.2,6]);AG=np.array([.48,.62,.75,.81,.85,1.09,1.5])
def tied(s,scale=1.,floor=.03,use=('BR','J','H','K')):
    br=s['bp']-s['rp'];MG=s['gm']+5*np.log10(s['parallax']/100);d=np.full(len(br),1.)
    kG=R['G']-.06*(br-.8);kBR=(R['BP']-R['RP'])-.04*(br-.8)
    for _ in range(40):
        ag=np.where(d<.35,.48*d/.35,np.interp(np.log10(d),DK,AG))*scale;d=.5*d+.5*10**((tg['G']-MG-ag)/5-2)
    a=ag/kG;c=((br+a*kBR-tg['BR'])/eBR)**2*('BR' in use)
    for n,m in(('J','j_m'),('H','h_m'),('K','ks_m')):
        if n in use:c=c+((s['gm']-s[m]+a*(kG-R[n])-(tg['G']-tg[n]))**2)/(er[{'K':'Ks'}.get(n,n)][i]**2+floor**2+np.nan_to_num(s[m[:-1]+'msigcom'],nan=.03)**2)
    return c,a,d,MG
if __name__=='__main__':
    for scale in(.7,1.,1.3):
        print('dust scale',scale)
        for f in('disc','halo','wd'):
            s=load(f't_{f}.csv');MG=s['gm']+5*np.log10(s['parallax']/100);k=np.isfinite(MG)&(s['bp']-s['rp']>.3)
            if f!='wd':k&=(MG>3.)&(MG<13-0*MG)
            s={n:v[k] for n,v in s.items()};c,a,d,M=tied(s,scale);o=np.argsort(c)[:4];print(' ',f,len(c),'min %.1f'%c.min(),'n<11.3(1%%): %d'%((c<11.34).sum()),[('chi2 %.1f Av %.2f d %.2f v %.0f MG %.1f'%(c[j],a[j],d[j],4.74*189.9*d[j],M[j])) for j in o])
    # inflated-WD case: WD colours with A_V at 1.0-4 kpc
    s=load('t_wd.csv')
    for av in(.95,1.03,1.08,1.4):
        c,_=chi(s,avs=[av]);j=np.argsort(c)[:3];MG=s['gm']+5*np.log10(s['parallax']/100);print('WD colours at Av',av,'chi2',np.round(c[j],1),'bprp0',np.round((s['bp']-s['rp'])[j],2),'n<11.3',(c<11.34).sum())
    h=load('t_halo.csv');MG=h['gm']+5*np.log10(h['parallax']/100);k=MG>3.5;c,_=chi({n:v[k] for n,v in h.items()});print('halo free Av, n<11.34:',(c<11.34).sum(),'of',k.sum())
