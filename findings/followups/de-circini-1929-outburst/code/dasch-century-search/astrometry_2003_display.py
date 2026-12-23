"""Independent astrometry of Monard's archived display image mon1.gif. Reference: Gaia DR3 at 2003.8."""
import numpy as np, json
from PIL import Image
from astropy.table import Table
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
im=np.array(Image.open('mon1.gif').convert('L'),float); H,W=im.shape
t=Table.read('gaia/field.ecsv'); ep=2003.8
RA0,DE0=229.46954,-61.95452
def xy(ra,de,pra,pde,e0):
    d=np.radians(DE0)
    de=np.asarray(de)+np.nan_to_num(pde)*(ep-e0)/3.6e6; ra=np.asarray(ra)+np.nan_to_num(pra)*(ep-e0)/3.6e6/np.cos(d)
    a=np.radians(ra-RA0);b=np.radians(de); c=np.sin(d)*np.sin(b)+np.cos(d)*np.cos(b)*np.cos(a)
    return np.degrees(np.cos(b)*np.sin(a)/c)*3600, np.degrees((np.cos(d)*np.sin(b)-np.sin(d)*np.cos(b)*np.cos(a))/c)*3600
f=lambda c:np.asarray(t[c].filled(0) if hasattr(t[c],'filled') else t[c],float)
E,N=xy(f('ra'),f('dec'),f('pmra'),f('pmdec'),2016.0); G=f('rp')
G=np.where(G>0,G,f('g')-.6)
P=np.array(xy(229.46949641454125,-61.954538336695855,-3.994,-4.248,2017.5)); NW=np.array(xy(229.46876986434134,-61.954288608227046,-5.164,-4.341,2017.5))
sky=np.median(im); yy,xx=np.mgrid[:H,:W]
# peaks
from scipy.ndimage import maximum_filter,gaussian_filter
s=gaussian_filter(im,1); pk=np.argwhere((maximum_filter(s,5)==s)&(s>sky+12))
pk=[p for p in pk if not((p[0]<24 and p[1]<125) or (p[0]>224 and p[1]>62)) and 6<p[0]<H-6 and 6<p[1]<W-6]
def fit(y0,x0,r=5,ceil=250,beta=3.0,circ=False):
    y0i,x0i=int(round(y0)),int(round(x0)); sl=np.s_[max(0,y0i-r):y0i+r+1,max(0,x0i-r):x0i+r+1]
    d=im[sl];X=xx[sl];Y=yy[sl]; sat=d>=ceil
    def model(p):
        a,x,y,w1,w2,th,b=p; dx=X-x;dy=Y-y; u=dx*np.cos(th)+dy*np.sin(th);v=-dx*np.sin(th)+dy*np.cos(th)
        return b+np.exp(a)*(1+(u/w1)**2+(v/(w1 if circ else w2))**2)**-beta
    def res(p):
        q=model(p)-d; q=np.where(sat,np.minimum(q,0),q); return q.ravel()
    o=least_squares(res,[np.log(max(d.max()-sky,20)*(3 if sat.any() else 1)),x0,y0,2,2,0,sky],loss='soft_l1',f_scale=4)
    return o.x[1],o.x[2],np.exp(o.x[0])*o.x[3]*abs(o.x[4]),int(sat.sum())
def nova(**k): return fit(130.4,161.6,r=8,**k)
stars=[fit(*p) for p in pk]; stars=np.array([q for q in stars if np.hypot(q[0]-161.6,q[1]-130.4)>8])
# match: scan scale/rotation/translation with nova near target, scored blind to P or NW
tree=None; sel=G<15.5
best=(-1,)
for sc in np.arange(1.0,4.0,.01):
  for rot in np.radians(np.arange(-10,10.1,1)):
    dx=-(stars[:,0]-161.6)*sc; dy=-(stars[:,1]-130.4)*sc
    e=dx*np.cos(rot)-dy*np.sin(rot); n=dx*np.sin(rot)+dy*np.cos(rot)
    if tree is None: tree=cKDTree(np.c_[E[sel],N[sel]])
    d,_=tree.query(np.c_[e,n]); q=(d<2.5).sum()-.02*np.median(d)
    if q>best[0]: best=(q,sc,rot)
print('match',best,len(stars))
def solve(stars,nv,quad=False,maxres=2.5,flx=False):
    A=lambda s:np.c_[np.ones(len(s)),s[:,0]-161.6,s[:,1]-130.4]+0. if not quad else np.c_[np.ones(len(s)),s[:,0]-161.6,s[:,1]-130.4,(s[:,0]-161.6)**2/1e2,(s[:,0]-161.6)*(s[:,1]-130.4)/1e2,(s[:,1]-130.4)**2/1e2]
    q,sc,rot=best; dx=-(stars[:,0]-161.6)*sc; dy=-(stars[:,1]-130.4)*sc
    pr=np.c_[dx*np.cos(rot)-dy*np.sin(rot),dx*np.sin(rot)+dy*np.cos(rot)]
    cat=np.c_[E[sel],N[sel]]; g=G[sel]
    for it in range(12):
        d,i=tree.query(pr); lim=max(maxres,6-it) 
        ok=d<lim
        B=A(stars); 
        w=np.ones(ok.sum())
        for _ in range(10):
            c=np.linalg.lstsq(B[ok]*w[:,None],cat[i[ok]]*w[:,None],rcond=None)[0]; r=cat[i[ok]]-B[ok]@c; w=1/np.sqrt(1+(np.hypot(*r.T)/.5)**2)
        pr=B@c
    nn=(A(np.array([nv]))@c)[0]
    # leave-one-out
    idx=np.where(ok)[0]; loo=[]
    for k in idx:
        m=idx[idx!=k]; w=1/np.sqrt(1+(np.hypot(*(cat[i[m]]-B[m]@c).T)/.5)**2)
        c2=np.linalg.lstsq(B[m]*w[:,None],cat[i[m]]*w[:,None],rcond=None)[0]; loo.append(np.r_[B[k]@c2-cat[i[k]],stars[k,2],g[i[k]],stars[k,3]])
    return nn,np.array(loo),np.hypot(*(c[1]))
out=[]
for name,kw,quad in [('moffat3',{},0),('moffat3_circ',dict(circ=True),0),('moffat2.5',dict(beta=2.5),0),('moffat5',dict(beta=5.),0),('moffat3_quad',{},1),('ceil200',dict(ceil=200),0)]:
    st=np.array([q for q in [fit(*p,**kw) for p in pk] if np.hypot(q[0]-161.6,q[1]-130.4)>8]); nv=nova(**kw)
    nn,loo,sc=solve(st,nv,quad); r=np.hypot(loo[:,0],loo[:,1]); br=loo[:,3]<12.3
    o=dict(method=name,n=len(loo),scale=round(float(sc),3),E_from_P=nn[0]-P[0],N_from_P=nn[1]-P[1],d_P=float(np.hypot(*(nn-P))),d_NW=float(np.hypot(*(nn-NW))),r68=float(np.percentile(r,68)),r95=float(np.percentile(r,95)),bright_n=int(br.sum()),bright_mean=[float(x) for x in loo[br][:,:2].mean(0)],bright_r68=float(np.percentile(r[br],68)) if br.any() else None)
    out.append(o); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items()})
# saturated centroid of clipped nova: geometric centre of >=250 and of threshold isophotes
for th in (100,150,200,250):
    m=(im>=th)&(np.hypot(xx-161.6,yy-130.4)<7); print('isophote',th,xx[m].mean(),yy[m].mean(),m.sum())
print('moffat nova',nova(),'P',P,'NW',NW)
json.dump(out,open('astrometry_2003_display.json','w'),indent=1)
Table(rows=[list(x) for x in loo],names=['dE','dN','flux','rp','sat']).write('astrometry_2003_loo.csv',overwrite=True)
