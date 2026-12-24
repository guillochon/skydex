import numpy as np,sys,collections
from astropy.io.votable import parse_single_table as P
I=np.load('instr.npz');cen=I['cen'];g=I['g'];gr=np.arange(300,1000,1.)
def rows(f):
    a=P(f).to_table();o=[]
    for r in a:
        d={}
        for b in('bp','rp'):
            x=np.asarray(r[b+'_pseudo_wavelength'],float);y=np.asarray(r[b+'_flux'],float);e=np.asarray(r[b+'_flux_error'],float)
            k=np.isfinite(y)&(e>0)&(x>5)&(x<55);R=np.array([np.interp(x[k],g,I[b][i]) for i in range(len(cen))]).T
            e=np.sqrt(np.median(e[k])**2*0+e[k]**2);d[b]=(x[k],y[k],e,R)
        o.append((float(r['rp_obs_time']),d))
    return o
def stack(sel):
    Y=np.concatenate([np.r_[d['bp'][1],d['rp'][1]] for _,d in sel]);E=np.concatenate([np.r_[d['bp'][2],d['rp'][2]] for _,d in sel])
    R=np.concatenate([np.r_[d['bp'][3],d['rp'][3]] for _,d in sel]);n=[len(d[b][1]) for _,d in sel for b in('bp','rp')]
    B=np.zeros((len(Y),len(n)));s=0
    for i,k in enumerate(n):B[s:s+k,i]=1;s+=k
    return Y,E,R,B
u=(cen-650)/300
def lin(Y,E,R,B,f,order):
    # f sampled on cen (flam); warp polynomial x f, plus constant per spectrum
    A=np.c_[np.array([R@(f*u**j) for j in range(order+1)]).T,B]
    c,*_=np.linalg.lstsq(A/E[:,None],Y/E,rcond=None);return (((Y-A@c)/E)**2).sum(),c,A
def samp(h,z):return np.interp(cen/(1+z),gr,np.nan_to_num(h),left=0,right=0)
def bbf(T):
    x=1.4388e7/(cen*T);return cen**-5./(np.exp(x)-1)*1e15
if __name__=='__main__':
    O=rows(sys.argv[1]);t=np.array([o[0] for o in O]);t0=2160.8;gs=np.unique(np.round(t))
    T=np.load('tplx.npy',allow_pickle=True)
    zs=[.037,.045,.052,.0737,.0914,.172]
    for G in gs:
        sel=[o for o in O if round(o[0])==G];D=stack(sel);Y,E,R,B=D
        print(f'=== day {G-round(t0):.0f} N={len(Y)} S/N={np.sqrt(((Y/E)**2).sum()):.0f}')
        for o in(1,2,3,4,6):
            b=min((lin(*D,bbf(T_),o)[0],T_) for T_ in(4000,5000,6000,8000,10000,15000));print(f'  smooth BBxpoly{o}: chi2={b[0]:.1f} T={b[1]}',end=';')
        print()
        res=[]
        for n,ty,z0,ph,eb,h in T:
            cv=np.isfinite(h);lo,hi=gr[cv][0],gr[cv][-1]
            for z in zs:
                if lo*(1+z)>470 or hi*(1+z)<800:continue
                h2=h.copy();k=np.where(cv)[0];
                # extrapolate with flat ends
                h2[:k[0]]=np.nanmedian(h[k[0]:k[0]+20]);h2[k[-1]+1:]=np.nanmedian(h[k[-1]-20:k[-1]]);f=np.interp(cen/(1+z),gr,h2)
                res.append((lin(*D,f,2)[0],n,ty,z,round(ph)))
        res.sort(key=lambda r:r[0])
        for r in res[:12]:print('   ',round(r[0],1),*r[1:])
        for z in zs:
            q=[r for r in res if r[3]==z][:1];print('   best at z',z,q)
        best={}
        for r in res:best.setdefault(r[1],r)
        print('   per SN:',[(n,round(r[0],0),r[3],r[4]) for n,r in list(best.items())[:16]])
