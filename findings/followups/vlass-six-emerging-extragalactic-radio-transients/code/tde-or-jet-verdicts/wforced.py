import glob,sys,numpy as np,pandas as pd,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS
from targets import T
n=sys.argv[1];ra,de=T[n];c=np.cos(np.radians(de));FW={1:6.1/2.75,2:6.4/2.75}
d=pd.read_csv(f'wise/{n}_field.csv');s=d[(d.w1mpro>10.5)&(d.w1mpro<16.2)].copy();s['kx']=(s.ra*c*1200).round();s['ky']=(s.dec*1200).round()
g=s.groupby(['kx','ky']).agg(ra=('ra','median'),dec=('dec','median'),m=('w1mpro','median'),n=('ra','size'));g=g[g.n>60].reset_index(drop=True)
g['r']=np.hypot((g.ra-ra)*c,g.dec-de)*3600;g=g[(g.r>18)&(g.r<230)]
P=np.array([(ra,de)]+[tuple(x) for x in g[['ra','dec']].values]);m=np.r_[np.nan,g.m.values]
rg=np.random.default_rng(3);B=[]
while len(B)<40:
    a,b=rg.uniform(-200,200,2)
    if np.hypot(a,b)>25:
        q=(ra+a/3600/c,de+b/3600)
        if (np.hypot((P[:,0]-q[0])*c,P[:,1]-q[1])*3600>18).all():B.append(q)
A=np.vstack([P,B]);R={1:[],2:[]}
for f in glob.glob(f'wcut/{n}_*.npz'):
    z=np.load(f);b=int(f[-5]);im=z['d'].astype(float);w=WCS(fits.Header.fromstring(str(z['h'])));x,y=w.all_world2pix(A[:,0],A[:,1],0);x-=z['x0'];y-=z['y0'];sg=FW[b]/2.355;o=np.full(len(A),np.nan)
    for i,(u,v) in enumerate(zip(x,y)):
        iu,iv=int(round(u)),int(round(v))
        if iu<14 or iv<14 or iu>=im.shape[1]-14 or iv>=im.shape[0]-14:continue
        s=im[iv-14:iv+15,iu-14:iu+15];yy,xx=np.mgrid[-14:15,-14:15];r=np.hypot(xx-(u-iu),yy-(v-iv));bk=s[(r>8)&(r<14)&np.isfinite(s)]
        if len(bk)<50:continue
        md=np.median(bk);sd=1.4826*np.median(abs(bk-md));md=np.median(bk[bk<md+2.5*sd]);k=(r<4)&np.isfinite(s)
        if k.sum()<45 :continue
        G=np.exp(-r[k]**2/2/sg**2);o[i]=(G@(s[k]-md))/(G@G)
    R[b].append(np.r_[float(z['mjd']),o])
np.random.seed(0);out=None
for b in(1,2):
    Q=np.array(R[b]);t=Q[:,0];F=Q[:,1:];e=np.floor((t-56600)/90).astype(int)
    br=np.where((m>10.5)&(m<14.3 if b==1 else m<14.0))[0];ref=np.nanmedian(F[:,br],axis=0);zp=np.nanmedian(F[:,br]/ref,axis=1);F=F/zp[:,None]
    ng=len(P);dm=np.nanmedian(F[:,br],axis=0);ZP=np.nanmedian(m[br]+2.5*np.log10(dm)) if b==1 else np.nan
    E=np.unique(e);M=[];S=[];N=[];Y=[]
    for k in E:
        q=F[e==k];md=np.nanmedian(q,axis=0);sd=1.4826*np.nanmedian(abs(q-md),axis=0);q=np.where(abs(q-md)<3.5*sd,q,np.nan);M.append(np.nanmean(q,0));nn=np.isfinite(q).sum(0);S.append(np.nanstd(q,0)/np.sqrt(np.maximum(nn-1,1)));N.append(nn[0]);Y.append((t[e==k].mean()-51544.5)/365.25+2000)
    M,S,N,Y=map(np.array,(M,S,N,Y));bl=M[:,ng:];bsd=1.4826*np.nanmedian(abs(bl-np.nanmedian(bl,0)),axis=1);pre=Y<2019.95
    base=np.nanmean(M[pre],0);print('==',n,'W%d'%b,'frames',len(t),'comp',len(br),'zp sd %.3f'%zp.std(),'base DN %.1f'%base[0],'epoch blank sd %.2f'%np.nanmedian(bsd),'ZP',ZP)
    sm=[i for i in range(1,ng) if .6<base[i]/base[0]<1.8 and np.isfinite(M[:,i]).sum()>12];X=(M[:,sm]-base[sm]);print('  similar',len(sm),'step(2020.5+ minus pre): target %.1f'%(np.nanmean(M[Y>2020.5,0])-base[0]),'controls sd %.1f'%(1.4826*np.nanmedian(abs((np.nanmean(M[Y>2020.5],0)-base)[sm]))),'max',np.round(np.nanmax(abs((np.nanmean(M[Y>2020.5],0)-base)[sm])),1),'peak target %.1f'%np.nanmax(M[:,0]-base[0]),'control peaks 50/max',np.round(np.nanpercentile(np.nanmax(X,0),[50,100]),1))
    df=pd.DataFrame(dict(yr=Y,n=N,f=M[:,0],e=np.hypot(S[:,0],0),ectl=1.4826*np.nanmedian(abs(X-np.nanmedian(X,1)[:,None]),axis=1),d=M[:,0]-base[0])).round(2);print(df.to_string(index=False));df.assign(band=b,base=base[0],blank=bsd).to_csv(f'wise/{n}_forced_w{b}.csv',index=False)
