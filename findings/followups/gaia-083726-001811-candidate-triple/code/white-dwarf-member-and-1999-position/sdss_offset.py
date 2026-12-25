# forced two-star fit to 1999-2000 SDSS frames; PSF = nearby stars on the same frame
import numpy as np,bz2,glob,io,csv
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import spline_filter,map_coordinates
from scipy.optimize import least_squares
import warnings;warnings.filterwarnings('ignore')
G=[r for r in csv.DictReader(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../../../code/gaia-083726-001811-candidate-triple/field.csv')))]
psf0=[(float(r['ra']),float(r['dec']),float(r['phot_g_mean_mag'])) for r in G if 14.8<float(r['phot_g_mean_mag'])<18.6]
A=(129.36133507,.3031529)
H=8;YY,XX=np.mgrid[-H:H+1,-H:H+1]
def stamp(im,x,y,h):
    x,y=int(round(x)),int(round(y));
    if min(x,y)<h or x+h>=im.shape[1] or y+h>=im.shape[0]:return None
    return im[y-h:y+h+1,x-h:x+h+1].astype(float)
data={}
for run,cc,f,mjd in [('000756',4,'0090',51259),('001462',1,'0026',51669),('001897',1,'0048',51875)]:
  for b in 'ugriz':
    h=fits.open(io.BytesIO(bz2.open(f'frame-{b}-{run}-{cc}-{f}.fits.bz2').read()));im=h[0].data;W=WCS(h[0].header)
    x,y=W.all_world2pix([A],0)[0];t=stamp(im,x,y,H)
    J=np.array([W.all_world2pix([[A[0]+1/3600,A[1]]],0)[0]-[x,y],W.all_world2pix([[A[0],A[1]+1/3600]],0)[0]-[x,y]]) # px per arcsec E,N
    P=[]
    for ra,de,g in psf0:
        px,py=W.all_world2pix([[ra,de]],0)[0]
        if np.hypot(px-x,py-y)<12:continue
        s=stamp(im,px,py,H+6)
        if s is None or not np.isfinite(s).all():continue
        s=s-np.median(np.r_[s[0],s[-1],s[:,0],s[:,-1]]);pk=s[H+3:H+10,H+3:H+10].max();n=1.48*np.median(abs(s[0]-np.median(s[0])))
        if pk/n>25:P.append((pk/n,s/s.sum(),(ra,de)))
    P.sort(key=lambda a:-a[0]);data[run,b]=(t,J,P,1.48*np.median(abs(im-np.median(im))))
def model(P,J,xy,fl):
    x0=xy@J  # px
    return sum(a*map_coordinates(P,[YY+H+6-v[1],XX+H+6-v[0]],order=3,prefilter=False) for a,v in zip(fl,x0))
def fit(run,k,bands='ugriz'):
    D=[]
    for b in bands:
        t,J,P,s=data[run,b]
        if not P:continue
        D.append((b,t,J,spline_filter(P[k%len(P)][1]),s))
    def res(z,full=False):
        o=[];F=[]
        for i,(b,t,J,P,s) in enumerate(D):
            c=z[2+2*i:4+2*i] # position of A in this band (registration nuisance)
            M=np.array([model(P,J,np.array([c]),[1]).ravel(),model(P,J,np.array([c+z[:2]]),[1]).ravel(),np.ones(t.size)]).T
            q=np.linalg.lstsq(M,t.ravel(),rcond=None)[0];F.append(q);o.append((t.ravel()-M@q)/np.hypot(s,.03*np.maximum(t.ravel(),0)))
        return F if full else np.concatenate(o)
    best=None
    for st in [(-.25,-.74),(-.17,-1.29),(0,-.4)]:
        r=least_squares(res,np.r_[st,np.zeros(2*len(D))],x_scale=.1)
        if best is None or r.cost<best.cost:best=r
    C={}
    for n,v in dict(shared=(-.2486,-.7436),fixedbg=None).items():
        if v is None:
            dt=2017.5-{'000756':1999.22,'001462':2000.34,'001897':2000.91}[run];v=(-.2486+.0045*dt*-1*-1,-.7436-.0297*dt)
        r=least_squares(lambda q:res(np.r_[v,q]),best.x[2:],x_scale=.1);C[n]=(tuple(np.round(v,3)),round(2*r.cost,1))
    cov=np.linalg.pinv(best.jac.T@best.jac)
    F=res(best.x,True)
    return best.x[:2],np.sqrt(np.diag(cov))[:2],2*best.cost,len(best.fun),C,{d[0]:(round(22.5-2.5*np.log10(max(q[0],1e-3)),2),round(22.5-2.5*np.log10(max(q[1],1e-3)),2)) for d,q in zip(D,F)}
if __name__=='__main__':
    print({k:len(v[2]) for k,v in data.items()})
    for run in ['000756','001462','001897']:
        for k in range(3):
            z,e,c,n,C,F=fit(run,k);print(run,k,'B-A',z.round(3),e.round(3),'sep %.3f'%np.hypot(*z),'chi2 %.0f/%d'%(c,n),C,F,flush=True)
