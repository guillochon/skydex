import pickle,numpy as np,warnings; warnings.simplefilter('ignore')
from scipy import ndimage as nd; from scipy.spatial import cKDTree; from astropy.table import Table
V=pickle.load(open('V.pkl','rb')); RF=np.load('RF.npy'); P=np.load('tpos.npy'); T=(334.583555,40.546721); C=np.cos(np.radians(T[1])); rng=np.random.default_rng(2)
for v in V:
  def px(E,w=v['w'],cf=v['cf']): E=np.atleast_2d(E); z=np.c_[np.ones(len(E)),E]@cf; return w.all_world2pix(np.c_[T[0]+z[:,0]/C/3600,T[1]+z[:,1]/3600],0)
  v['px']=px
yy,xx=np.mgrid[-10:11,-10:11]
def cut(d,x,y):
  i,j=int(round(x)),int(round(y)); c=d[j-10:j+11,i-10:i+11]; return (c,x-i,y-j) if c.shape==(21,21) else (None,0,0)
tr=cKDTree(RF); nn=tr.query(RF,k=2)[0][:,1]
NBR=np.array([[1.196,0.02]])  # refined below
def epsf(v):
  S=[]
  for E in RF[(nn>.45)&(np.hypot(*RF.T)<25)]:
    x,y=v['px'](E)[0]; c,u,w=cut(v['d'],x,y)
    if c is None or not np.isfinite(c).all(): continue
    r=np.hypot(xx-u,yy-w); b=np.median(c[(r>6)&(r<10)]); n=1.48*np.median(abs(c[(r>6)&(r<10)]-b)); c=c-b; f=c[r<3].sum(); sn=f/(n*5.3)
    con=c[r<1.5].sum()/f
    if f*v['q']<800 or sn<40 or f*v['q']>5e4: continue
    # recentre
    a,b2=u,w
    for _ in range(10):
      W=np.exp(-((xx-a)**2+(yy-b2)**2)/4.5)*c; t=W.sum(); a+=2*(W*(xx-a)).sum()/t; b2+=2*(W*(yy-b2)).sum()/t
    if not(abs(a-u)<1 and abs(b2-w)<1): continue
    S.append((con,nd.shift(c/f,(-b2,-a),order=3)))
  con=np.array([s[0] for s in S]); hi=np.percentile(con,75); k=(con>hi-.06)&(con<hi+.08); Q=np.median([s[1] for s,kk in zip(S,k) if kk],0); return Q/Q[np.hypot(xx,yy)<3].sum(),k.sum()
def fit(v,E,R=5):
  x,y=v['px'](E)[0]; c,u,w=cut(v['d'],x,y)
  if c is None: return np.nan
  r=np.hypot(xx-u,yy-w); g=(r<R)&np.isfinite(c); A=np.c_[nd.shift(v['P'],(w,u),order=3)[g],np.ones(g.sum()),xx[g],yy[g]]; D=c[g]; W=np.ones(len(D),bool)
  for _ in range(3):
    s=np.linalg.lstsq(A[W],D[W],rcond=None)[0]; e=D-A@s; W=abs(e)<4*1.48*np.median(abs(e))+.15*abs(s[0])*A[:,0]
  return s[0]*v['q']
EE={'F350LP':.79,'F555W':.80,'F814W':.725}   # approx. encircled energy, r=0.12" WFC3
rows=[];ctls={};cmpx={}
CS=RF[(nn>.45)&(np.hypot(*RF.T)<16)]
for v in V:
  v['P'],n=epsf(v); acs='jey' in v['p']; ee=.80 if acs else EE[v['f']]; v['q']/=ee
  if v is V[0]:
    E=[]
    while len(E)<300:
      z=P+rng.uniform(-3.5,3.5,2)
      if .25<np.hypot(*(z-P)) and tr.query(z)[0]>.25: E.append(z)
    E=np.array(E)
  f=fit(v,P); c=np.array([fit(v,z) for z in E]); x=v['px'](np.vstack([P,E])); sd=[]
  for a,b in x:
    q,u,w=cut(v['d'],a,b); sd.append(1.48*np.nanmedian(abs(q-nd.median_filter(np.nan_to_num(q),7))) if q is not None else np.nan)
  sd=np.array(sd); k=np.argsort(abs(np.log(sd[1:]/sd[0])))[:120]; g=c[k]; g=g[np.isfinite(g)]; m=np.median(g); er=1.48*np.median(abs(g-m)); out3=np.mean(abs(g-m)>3*er)
  nb=[fit(v,z) for z in [(1.196,.0)]]
  cmpx[v['p']]=np.array([fit(v,z,4) for z in CS]); ctls[v['p']]=c
  rows.append((v['p'],v['date'],v['mjd'],v['f']+('_ACS' if acs else ''),int(n),round(f,1),round(er,1),round(m,1),round(float(out3),3))); print(*rows[-1],flush=True)
F=np.array([cmpx[v['p']] for v in V]); pickle.dump((rows,F,CS,ctls),open('psf.pkl','wb'))
ACS=[i for i,r in enumerate(rows) if 'ACS' in r[3]]
t=np.array([rows[i][5]-rows[i][7] for i in ACS]); c=np.array([ctls[rows[i][0]]-rows[i][7] for i in ACS]); e=np.array([rows[i][6] for i in ACS]); w=1/e**2
st=(c*w[:,None]).sum(0)/w.sum(); print('ACS stack %.1f control scatter %.1f'%((t*w).sum()/w.sum(),1.48*np.nanmedian(abs(st-np.nanmedian(st)))),'pct',np.nanpercentile(st,[5,16,50,84,95,99]))
