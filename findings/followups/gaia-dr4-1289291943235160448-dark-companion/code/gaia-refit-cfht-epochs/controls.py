"""Comparison stars, reduced from raw exactly like the target: gain of an orbit and of smooth curves over a single star, and cross-prediction between Gaia's two fields of view."""
import glob,os,sys;from combined import *
from scipy.optimize import minimize
def base(D,X,s):return np.linalg.lstsq(X/s[:,None],D.y/s,rcond=None)[0]
def go(f):
    d=load(f);d=d[d['s']<3];G=gaia_data(d);s=np.hypot(G.sig,.05);B=np.column_stack([G.L,G.pf]);chi=lambda X:(((G.y-X@base(G,X,s))/s)**2).sum();c1=chi(B)
    pol=np.column_stack([B]+[G.ce*G.t**k for k in(2,3)]+[G.cn*G.t**k for k in(2,3)])
    def orbX(q,m=slice(None)):
        P,e,tp=np.exp(q[0]),1/(1+np.exp(-q[1]))*.99,q[2];E=kep(2*np.pi*(G.t-tp)/P,e);X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E);return np.column_stack([B,X*G.cn,X*G.ce,Y*G.cn,Y*G.ce])
    def fun(q):return chi(orbX(q)) if .7<q[0]<5 else 1e9
    r=min((minimize(fun,[np.log(P),2.,tp],method='Nelder-Mead',options=dict(maxiter=350)) for P in(4.,12.,25.) for tp in(-1.5,0.,.7,1.8)),key=lambda r:r.fun)
    out=[os.path.basename(f)[:-4],len(d),c1,c1-chi(pol),c1-r.fun,np.exp(r.x[0]),.99/(1+np.exp(-r.x[1])),r.x[2]+2017.5]
    X=orbX(r.x)                         # fit shape and size on one field of view, predict the other with only the five basic parameters free
    for a in(1,-1):
        m=a*d['zeta']>0;f1=lambda q:(lambda X:(((G.y-X@np.linalg.lstsq((X/s[:,None])[m],(G.y/s)[m],rcond=None)[0])/s)[m]**2).sum())(orbX(q)) if .7<q[0]<5 else 1e9
        q=minimize(f1,r.x,method='Nelder-Mead',options=dict(maxiter=300)).x;X=orbX(q);b=np.linalg.lstsq((X/s[:,None])[m],(G.y/s)[m],rcond=None)[0];y2=G.y-X[:,5:]@b[5:];k=~m
        rs=lambda y:(((y-B@np.linalg.lstsq((B/s[:,None])[k],(y/s)[k],rcond=None)[0])/s)[k]**2).sum();out+=[k.sum(),rs(G.y),rs(y2)]
    return out
if __name__=='__main__':
    rows=[]
    for f in ['epoch_astrometry_raw.csv']+sorted(glob.glob('comparison/*.csv')):
        rows.append(go(f));print(*[x if isinstance(x,str) else round(float(x),2) for x in rows[-1]],flush=True)
    pd.DataFrame(rows,columns='star n chi2_single gain_cubic gain_orbit P e tp n_fovB line_B orbitA_on_B n_fovA line_A orbitB_on_A'.split()).round(3).to_csv('controls_gaia.csv',index=False)
