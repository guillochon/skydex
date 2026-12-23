import glob,numpy as np,os,warnings,urllib.request,urllib.parse,io; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table
from scipy import ndimage as nd; from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
T=(334.583555,40.546721); X0=(T[0]); 
if __name__=='__main__' and not os.path.exists('gaia.csv'):
  q=f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag as g,phot_bp_mean_mag bp,phot_rp_mean_mag rp FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{T[0]},{T[1]},0.17))"
  open('gaia.csv','wb').write(urllib.request.urlopen('https://gea.esac.esa.int/tap-server/tap/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)),timeout=60).read())
def go(p):
  h=fits.open(p); hd=h[1].header; d=h[1].data.astype('f4'); sat=~np.isfinite(d)|(d>60000); d[sat]=65000
  g=Table.read('gaia.csv',format='csv'); dt=2014.81-2016
  ra=g['ra']+np.nan_to_num(np.ma.filled(g['pmra'].astype(float),0))*dt/3.6e6/np.cos(np.radians(T[1])); de=g['dec']+np.nan_to_num(np.ma.filled(g['pmdec'].astype(float),0))*dt/3.6e6
  w=WCS(hd); gx,gy=w.all_world2pix(ra,de,0); ok=(gx>60)&(gx<2040)&(gy>20)&(gy<4590)&(g['g']>16.5)&(g['g']<21); gx,gy=gx[ok],gy[ok]
  s=d-nd.median_filter(d[::4,::4],15).repeat(4,0).repeat(4,1)[:d.shape[0],:d.shape[1]]
  s[:, :55]=0; s[:,2095:]=0; sm=nd.gaussian_filter(s,1.5); n=1.48*np.median(abs(sm[500:4000:7,100:2000:7]))
  pk=(sm==nd.maximum_filter(sm,9))&(sm>8*n)&~nd.binary_dilation(sat,iterations=5); y,x=np.nonzero(pk); f=sm[y,x]; i=np.argsort(-f)[:1500]; y,x=y[i],x[i]
  tx0,ty0=[float(q) for q in w.all_world2pix(T[0],T[1],0)]
  near=np.hypot(gx-tx0,gy-ty0)<900; gx,gy=gx[near],gy[near]; nn=np.hypot(x-tx0,y-ty0)<1000; y,x=y[nn],x[nn]
  dx=(x[:,None]-gx[None]).ravel(); dy=(y[:,None]-gy[None]).ravel(); m=(abs(dx)<120)&(abs(dy)<120)
  H,xe,ye=np.histogram2d(dx[m],dy[m],bins=np.arange(-120,121,2)); H=nd.uniform_filter(H,5); k=np.unravel_index(H.argmax(),H.shape); ox,oy=xe[k[0]]+1,ye[k[1]]+1
  def cen(x,y):
    c=[]
    for a,b in zip(x,y):
      a0,b0=int(a),int(b); q=s[b0-6:b0+7,a0-6:a0+7]
      if q.shape!=(13,13): c.append((np.nan,)*4); continue
      yy,xx=np.mgrid[-6:7,-6:7]; u=v=0.
      for _ in range(12):
        W=np.exp(-((xx-u)**2+(yy-v)**2)/2/2.2**2)*q; t=W.sum(); u,v=u+2*((W*(xx-u)).sum()/t),v+2*((W*(yy-v)).sum()/t)
        if not(abs(u)<4 and abs(v)<4): u=v=np.nan;break
      r2=0
      c.append((a0+u,b0+v,q.sum(),q.max()/q.sum()))
    return np.array(c)
  C=cen(x,y); tr=cKDTree(np.c_[gx+ox,gy+oy]); A=None; r=8
  good=np.isfinite(C[:,0]); C=C[good]
  px,py=gx+ox,gy+oy; r=12
  F=lambda u,v:np.c_[np.ones_like(u),u,v,u*u,u*v,v*v]
  for it in range(9):
    D,i=cKDTree(np.c_[px,py]).query(C[:,:2]); m=D<r
    n_=3 if it<4 else 6
    u=(gx-tx0)/1000; v=(gy-ty0)/1000; B=lambda u,v:F(u,v)[:,:n_]
    M=B(u[i[m]],v[i[m]]); cx=np.linalg.lstsq(M,C[m,0],rcond=None)[0]; cy=np.linalg.lstsq(M,C[m,1],rcond=None)[0]; px,py=B(u,v)@cx,B(u,v)@cy; r=max(.6,r*.65)
  res=np.hypot(C[m,0]-px[i[m]],C[m,1]-py[i[m]])
  u0=v0=np.zeros(1); tx,ty=(B(u0,v0)@cx)[0],(B(u0,v0)@cy)[0]
  x0,y0=int(tx)-250,int(ty)-250; cut=d[y0:y0+501,x0:x0+501]
  bias=np.median(d[4000:4600,2150:2290]); 
  o=fits.ImageHDU(cut-bias); o.header['TX']=tx-x0;o.header['TY']=ty-y0; o.header['FILT']=h[0].header['FILTER'][0]; o.header['X0']=x0;o.header['Y0']=y0
  for j in range(6): o.header[f'CX{j}']=cx[j];o.header[f'CY{j}']=cy[j]
  for kk in('CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2'): o.header['O'+kk[:7]]=hd[kk]
  o.writeto('lbtcut/'+os.path.basename(p)[:-3],overwrite=True)
  return os.path.basename(p),h[0].header['FILTER'],round(tx,1),round(ty,1),int(m.sum()),round(float(np.median(res)),3),round(float(np.median(cut)-bias),1),round(ox,1),round(oy,1)
if __name__=='__main__':
  with ProcessPoolExecutor(3) as e:
    for r in e.map(go,sorted(glob.glob('lbt/*.gz'))): print(*r,flush=True)
