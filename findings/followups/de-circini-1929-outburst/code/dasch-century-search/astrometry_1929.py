"""Independent 1929 astrometry on the three April MF plates: empirical-template fits, quadratic or affine map with leave-one-out."""
import numpy as np,search as S,glob,json
from astropy.io import fits
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
B=S.B; out={}; R=10
def star(ra,de,pra,pde,ep,yr): return np.array(S.proj(ra+pra*(yr-ep)/3.6e6/np.cos(np.radians(de)),de+pde*(yr-ep)/3.6e6))
yr=1929.25; X0,Y0=S.proj(S.ra+S.pra*(yr-2016)/3.6e6/np.cos(np.radians(S.DE0)),S.de+S.pde*(yr-2016)/3.6e6)
P=star(229.46949641454125,-61.954538336695855,-3.994,-4.248,2017.5,yr); NW=star(229.46876986434134,-61.954288608227046,-5.164,-4.341,2017.5,yr)
dNW=(NW-P)*[-1.44,1.44]; print('NW-P E,N',dNW)
bright=np.where(B<17.2)[0]; tb=cKDTree(np.c_[X0[bright],Y0[bright]])
def isolated(i,r=20):
    return all(bright[j]==i or B[bright[j]]>B[i]+2.7 for j in tb.query_ball_point((X0[i],Y0[i]),r/1.44))
cand=[i for i in np.where((B>12.3)&(B<14.7)&(X0>25)&(X0<810)&(Y0>25)&(Y0<810)&(np.hypot(X0-417,Y0-417)*1.44>60))[0] if isolated(i)]
print('controls',len(cand))
g=np.mgrid[-R:R+1,-R:R+1]
plates={'mf12944':0,'mf12945':0,'mf12956':0}
allres={}
for pl in plates:
    z=fits.getdata(glob.glob(f'sess/cutouts/*{pl}*')[0]).astype(float)
    def cut(x,y): return map_coordinates(z,[g[0]+y,g[1]+x],order=3,mode='nearest')
    r=[json.loads(l) for l in open('all.jsonl') if pl in l][0]; dx,dy=r['tx']-417,r['ty']-417
    pos={i:np.array([X0[i]+dx,Y0[i]+dy]) for i in cand}; pos['T']=P+[dx,dy]
    tmpl=None
    for it in range(5):
        st=[]; amp={}
        for k,p in pos.items():
            c=cut(*p); bk=np.median(np.r_[c[0],c[-1],c[:,0],c[:,-1]]); c=c-bk
            if tmpl is None:
                q=gaussian_filter(c,1.5); j=np.unravel_index((q*(np.hypot(*g)<6)).argmax(),q.shape); w=np.exp(-((g[0]-(j[0]-R))**2+(g[1]-(j[1]-R))**2)/2/3.**2)*np.clip(c,0,None); d=np.array([(w*g[1]).sum(),(w*g[0]).sum()])/w.sum(); a=c.max()
            else:
                def f(v): 
                    return ((v[2]*map_coordinates(tmpl,[g[0]-v[1]+R,g[1]-v[0]+R],order=1,mode='nearest')+v[3]+v[4]*g[0]+v[5]*g[1]-c)/300).ravel()
                o=least_squares(f,[0,0,c.max()/max(tmpl.max(),1),0,0,0],loss='soft_l1'); d=o.x[:2]; a=o.x[2]
            pos[k]=p+np.clip(d,-4,4); amp[k]=a
            if k!='T': 
                c=cut(*pos[k]); bk=np.median(np.r_[c[0],c[-1],c[:,0],c[:,-1]]); st.append((c-bk)/max((c-bk)[R-2:R+3,R-2:R+3].mean(),50))
        tmpl=np.median(st,axis=0)
    K=[k for k in pos if k!='T']; x=np.array([[X0[k],Y0[k]] for k in K]); y=np.array([pos[k] for k in K]); a=np.array([amp[k] for k in K]); am=np.median(a)
    f=lambda u,aa,mode: np.c_[np.ones(len(u)),(u-417)/400,((u-417)/400)**2,((u[:,0]-417)*(u[:,1]-417)/160000)[:,None]]+0 if mode=='q' else np.c_[np.ones(len(u)),(u-417)/400,(np.log(np.clip(aa,1e-3,None)/am))[:,None]]
    # map plate->sky so target needs no assumed identity
    def fit(m,mode):
        G=f(y[m],a[m],mode); w=np.ones(m.sum())
        for _ in range(15): c=np.linalg.lstsq(G*w[:,None],x[m]*w[:,None],rcond=None)[0]; e=x[m]-G@c; w=1/np.sqrt(1+(np.hypot(*e.T)/.6)**2)
        return c
    for mode in 'qa':
        m=np.ones(len(K),bool); c=fit(m,mode); t=(f(pos['T'][None],np.array([amp['T']]),mode)@c)[0]
        loo=np.array([(f(y[[i]],a[[i]],mode)@fit(np.arange(len(K))!=i,mode))[0]-x[i] for i in range(len(K))])*[-1.44,1.44]
        off=(t-P)*[-1.44,1.44]; allres[pl,mode]=(off,loo); print(pl,mode,'T-P E,N',off.round(2),'dP',np.hypot(*off).round(2),'dNW',np.hypot(*(off-dNW)).round(2),'r68 single',np.percentile(np.hypot(*loo.T),68).round(2),'amp',round(amp['T']/am,2))
for mode in 'qa':
  for sel in (['mf12944','mf12945','mf12956'],['mf12944','mf12956']):
    o=np.mean([allres[p,mode][0] for p in sel],0); l=np.mean([allres[p,mode][1] for p in sel],0); r=np.hypot(*l.T)
    swap=(np.hypot(*(l-dNW).T)<r).mean()
    # empirical density of control residual vectors at the two hypotheses (gaussian kernel 0.3")
    den=lambda v: np.mean(np.exp(-((l-v)**2).sum(1)/2/.3**2))
    k=dict(mode=mode,plates=len(sel),off=[float(q) for q in o],dP=float(np.hypot(*o)),dNW=float(np.hypot(*(o-dNW))),n=len(r),r68=float(np.percentile(r,68)),r95=float(np.percentile(r,95)),swap=float(swap),frac_ge_dNW=float((r>=np.hypot(*(o-dNW))).mean()),density_ratio=float(den(o)/max(den(o-dNW),1e-9)))
    print(k); out[f'{mode}{len(sel)}']=k
json.dump(out,open('astrometry_1929.json','w'),indent=1)
