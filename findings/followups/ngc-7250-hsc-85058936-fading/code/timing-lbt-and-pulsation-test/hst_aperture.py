import glob,numpy as np,warnings; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table; from scipy import ndimage as nd
from scipy.spatial import cKDTree
from photutils.aperture import CircularAperture as CA, aperture_photometry as ap
T=(334.583555,40.546721); C=np.cos(np.radians(T[1])); rng=np.random.default_rng(1)
def rd(p):
  h=fits.open(p); d=h['SCI'].data.astype('f8'); H=h['SCI'].header; w=WCS(H); wt=h['WHT'].data; d[~np.isfinite(d)|(wt<=0)]=np.nan
  p0=h[0].header; f=p0.get('FILTER') or p0['FILTER2']; q=H['PHOTFLAM']*H['PHOTPLAM']**2/2.99792458e18*1e32
  return d,w,q,f,p0['DATE-OBS'],0.5*(p0['EXPSTART']+p0['EXPEND']),p0['EXPTIME']
def det(d,s=1.5):
  g=np.nan_to_num(d); b=nd.zoom(nd.median_filter(g[::4,::4],9),4,order=1)[:g.shape[0],:g.shape[1]]; b=np.pad(b,((0,g.shape[0]-b.shape[0]),(0,g.shape[1]-b.shape[1])),mode='edge'); r=g-b; sm=nd.gaussian_filter(r,1.2); n=1.48*np.median(abs(sm-np.median(sm))); pk=(sm==nd.maximum_filter(sm,11))&(sm>12*n); y,x=np.nonzero(pk); return x.astype(float),y.astype(float),r
def cen(r,x,y,s=1.6):
  o=[]
  for a,b in zip(x,y):
    i,j=int(round(a)),int(round(b)); c=r[j-6:j+7,i-6:i+7]
    if c.shape!=(13,13): o.append((np.nan,np.nan)); continue
    yy,xx=np.mgrid[-6:7,-6:7]; u,v=a-i,b-j
    for _ in range(12):
      W=np.exp(-((xx-u)**2+(yy-v)**2)/2/s**2)*c; t=W.sum(); u+=2*(W*(xx-u)).sum()/t; v+=2*(W*(yy-v)).sum()/t
      if not(abs(u)<3 and abs(v)<3): u=v=np.nan; break
    o.append((i+u,j+v))
  return np.array(o)
def bgphot(d,xy,r=3.,a0=7,a1=13):
  xy=np.atleast_2d(xy); o=[]
  for x,y in xy:
    i,j=int(round(x)),int(round(y)); c=d[j-15:j+16,i-15:i+16]
    if c.shape!=(31,31): o.append(np.nan); continue
    yy,xx=np.mgrid[-15:16,-15:16]; R=np.hypot(xx-(x-i),yy-(y-j)); g=(R>a0)&(R<a1)&np.isfinite(c); v=c[g]
    for _ in range(5): 
      m=np.median(v); s=1.48*np.median(abs(v-m)); v=v[abs(v-m)<2.5*s]
    # local plane from clipped annulus
    k=g&(abs(c-np.median(v))<2.5*s); A=np.c_[np.ones(k.sum()),xx[k],yy[k]]; cf=np.linalg.lstsq(A,c[k],rcond=None)[0]
    z=np.nan_to_num(c-(cf[0]+cf[1]*xx+cf[2]*yy)); o.append(float(ap(z,CA((15+x-i,15+y-j),r))['aperture_sum'][0]))
  return np.array(o)
# reference: deep ACS visit 24
d,w,*_=rd('hst/jeyr24010_cut.fits'); x,y,r=det(d); c=cen(r,x,y); k=np.isfinite(c[:,0]); sky=w.all_pix2world(c[k],0); 
RF=np.c_[(sky[:,0]-T[0])*C*3600,(sky[:,1]-T[1])*3600]
def wrk(p):
  d,w,q,f,dt,mjd,et=rd(p); x,y,r=det(d); c=cen(r,x,y); c=c[np.isfinite(c[:,0])]; s=w.all_pix2world(c,0); S=np.c_[(s[:,0]-T[0])*C*3600,(s[:,1]-T[1])*3600]
  dx=(S[:,None]-RF[None]).reshape(-1,2); m=(abs(dx)<1).all(1); H,a,b=np.histogram2d(*dx[m].T,bins=np.arange(-1,1.01,.04)); H=nd.uniform_filter(H,3); i=np.unravel_index(H.argmax(),H.shape); o=np.array([a[i[0]]+.02,b[i[1]]+.02])
  A=np.c_[np.ones(len(RF)),RF]; pr=RF+o; rr=.12
  for _ in range(6):
    D,i=cKDTree(pr).query(S); m=D<rr; cf=np.linalg.lstsq(A[i[m]],S[m],rcond=None)[0]; pr=A@cf; rr=max(.03,rr*.7)
  res=np.sqrt(np.mean((S[m]-pr[i[m]])**2))
  def px(E): E=np.atleast_2d(E); z=np.c_[np.ones(len(E)),E]@cf; return w.all_world2pix(np.c_[T[0]+z[:,0]/C/3600,T[1]+z[:,1]/3600],0)
  return dict(w=w,d=d,q=q,f=f,date=dt,mjd=mjd,et=et,n=int(m.sum()),res=res,p=p[4:13],raw=c,S=S,cf=cf)
if __name__=='__main__':
  fs=[p for p in sorted(glob.glob('hst/*_cut.fits')) if not p[4:13] in('ic130a020','ic130b020','ic130e020')]
  from concurrent.futures import ProcessPoolExecutor
  with ProcessPoolExecutor(3) as e: V=list(e.map(wrk,fs))
  for v in V:
    def px(E,w=v['w'],cf=v['cf']): E=np.atleast_2d(E); z=np.c_[np.ones(len(E)),E]@cf; return w.all_world2pix(np.c_[T[0]+z[:,0]/C/3600,T[1]+z[:,1]/3600],0)
    v['px']=px
  print('aligned',flush=True)
  V.sort(key=lambda v:v['mjd'])
  # target position in ref frame from F350LP detections
  L=[]
  for v in V:
    if v['f']=='F350LP':
      t=v['px']((0,0))[0]; i0,j0=int(t[0])-40,int(t[1])-40; sub=np.nan_to_num(v['d'][j0:j0+81,i0:i0+81]); r=sub-nd.median_filter(sub,21); z=cen(r,[t[0]-i0],[t[1]-j0],1.3)[0]+[i0,j0]; J=np.array([(v['px']((0,0))-v['px']((.1,0)))[0],(v['px']((0,0))-v['px']((0,.1)))[0]])/-.1
      L.append(np.linalg.solve(J.T,z-t))
  L=np.array(L); P=np.median(L,0); print('target offset (ref frame, arcsec)',P,'scatter',L.std(0))
  np.save('tpos.npy',P)
  # comparison: refs stars, isolated
  tr=cKDTree(RF); iso=np.array([len(tr.query_ball_point(z,.5))==1 for z in RF]); near=np.hypot(*RF.T)<22; CS=RF[iso&near][:400]; print(len(CS),'comparison'); import pickle; pickle.dump([{k:v[k] for k in v if k!='px'} for v in V],open('V.pkl','wb')); np.save('RF.npy',RF); np.save('CS.npy',CS)
  out=[];cmpf={}
  for v in V:
    x,y=v['px'](CS).T; f3=bgphot(v['d'],np.c_[x,y])*v['q']; f10=bgphot(v['d'],np.c_[x,y],8,10,15)*v['q']
    b=(f3>1500)&(f3<300000)&np.isfinite(f10); rat=f10[b]/f3[b]; rat=rat[(rat>1.05)&(rat<1.5)]; ac=np.median(rat); nac=len(rat); sac=1.25*np.std(rat)/max(1,nac)**.5; ee={'F350LP':.885,'F555W':.90,'F814W':.88}[v['f']] if 'jey' not in v['p'] else .90
    k=ac/ee
    t=v['px'](P)[0]; ft=bgphot(v['d'],t)[0]*v['q']*k
    # controls: same spike geometry: random positions 0.4-4" away, off sources
    E=[];
    while len(E)<250:
      z=P+rng.uniform(-4,4,2)
      if .3<np.hypot(*(z-P)) and tr.query(z)[0]>.3: E.append(z)
    cx=v['px'](np.array(E)); cf=bgphot(v['d'],cx)*v['q']*k; sb=np.array([np.nanmedian(v['d'][int(b)-13:int(b)+14,int(a)-13:int(a)+14]) for a,b in cx]); st=np.nanmedian(v['d'][int(t[1])-13:int(t[1])+14,int(t[0])-13:int(t[0])+14])
    near=np.argsort(abs(sb-st))[:150]; g=cf[near]; m0=np.nanmedian(g); er=1.48*np.nanmedian(abs(g-m0))
    out.append((v['p'],v['date'],round(v['mjd'],3),v['f'],v['et'],round(ft,1),round(er,1),round(m0,1),round(k,3),nac,round(sac,3),v['n'],round(v['res']*1e3,1))); print(*out[-1],flush=True); cmpf[v['p']]=f3*k
  Table(rows=out,names='visit date mjd filt exp flux err ctlmed apc nac sac nalign rms_mas'.split()).write('hst_phot.csv',overwrite=True)
  np.savez('cmp.npz',CS=CS,**cmpf)
