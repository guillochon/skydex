import numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS
rows=[l.rstrip('\n').split('\t') for l in open('plates/sdss.tsv') if l[:2]=='16']
def fl(s):
    try:return float(s)
    except:return np.nan
S=np.array([[fl(c) for c in r[:6]] for r in rows]);S=S[np.unique(np.round(S[:,:2],4),axis=0,return_index=True)[1]];S=S[(S[:,2]==6)]
cr=lambda a,b:np.hypot((S[:,0]-a)*np.cos(np.radians(9.1)),S[:,1]-b)*3600
iso=np.array([np.sort(cr(*s[:2]))[1]>9 for s in S]);print('stars',len(S),'isolated',iso.sum())
T=(163.6270994,9.1185924);print('SDSS stars within 8" of target',S[cr(*T)<8])
rng=np.random.default_rng(1);out={}
for n,b in(('red',4),('blue',3)):
    h=fits.open(f'plates/sky_{n}.fits')[0];d=h.data.astype(float);w=WCS(h.header);yy,xx=np.indices(d.shape);px=abs(h.header['CDELT2'])*3600
    def ap(x,y,r=2.6/1.7):
        a,c=int(round(x)),int(round(y));
        if a<16 or c<16 or a>d.shape[1]-17 or c>d.shape[0]-17:return np.nan
        s=np.s_[c-15:c+16,a-15:a+16];R=np.hypot(xx[s]-x,yy[s]-y);an=d[s][(R>5)&(R<14)];m=np.median(an);m=np.median(an[abs(an-m)<3*1.4826*np.median(abs(an-m))])
        return ((d[s]-m)*np.clip(r+.5-R,0,1)).sum()
    x,y=w.all_world2pix(S[:,0],S[:,1],0);F=np.array([ap(*p) for p in zip(x,y)])
    # empirical noise: blank positions away from SDSS stars/galaxies
    A=np.array([[fl(c) for c in r[:2]] for r in rows]);ax,ay=w.all_world2pix(A[:,0],A[:,1],0);B=[]
    while len(B)<800:
        p=rng.uniform(20,d.shape[0]-20,2)
        if np.hypot(ax-p[0],ay-p[1]).min()>5:B.append(ap(*p))
    B=np.array(B);sig=1.4826*np.median(abs(B-np.median(B)));F0=np.median(B)
    tx,ty=map(float,w.all_world2pix(*T,0));fc=ap(tx,ty);ft=max(ap(tx+i*.5,ty+j*.5) for i in range(-2,3) for j in range(-2,3))
    BM=[];rr=np.random.default_rng(2)
    while len(BM)<400:
        p=rr.uniform(20,d.shape[0]-20,2)
        if np.hypot(ax-p[0],ay-p[1]).min()>5: BM.append(max(ap(p[0]+i*.5,p[1]+j*.5) for i in range(-2,3) for j in range(-2,3)))
    print(n,"centred S/N %.1f, best within 1 px %.1f; blank places reach that best value: %.3f"%((fc-F0)/sig,(ft-F0)/sig,np.mean(np.array(BM)>=ft)))
    m=S[:,b];col=S[:,3]-S[:,4];print(n,'pix%.2f noise %.0f; target %.0f (S/N %.1f)'%(px,sig,ft-F0,(ft-F0)/sig),'field',h.header.get('PLATEID'))
    for lo in np.arange(18,22.5,.5):
        q=iso&(m>lo)&(m<lo+.5)&np.isfinite(F);qn=q&(abs(col-.83)<.35)
        if q.sum()>2:print('  %s %.1f-%.1f n%d medianS/N %.1f frac>3sig %.2f | TNO-like colour n%d S/N %.1f frac %.2f'%('gr'[b==4],lo,lo+.5,q.sum(),np.median(F[q]-F0)/sig,np.mean((F[q]-F0)>3*sig),qn.sum(),np.median(F[qn]-F0)/sig if qn.sum() else np.nan,np.mean((F[qn]-F0)>3*sig) if qn.sum() else np.nan))
