# known-redshift Gaia supernovae through the same free-phase joint fit
import numpy as np,sys,csv,glob,os;sys.path.insert(0,'s')
src=open('s/xpjoint.py').read().split("t1=time.time()")[0];exec(src)
from concurrent.futures import ProcessPoolExecutor
def go(m):
    n,ty,z0,mag=m;O=rows(f'gctl/{n}.votable')
    O=[o for o in O if all(len(o[1][b][1])>30 for b in('bp','rp'))]
    if not O:return m,None
    t=np.array([o[0] for o in O]);sn=[np.sqrt(np.mean([max(np.mean((d[b][1]/d[b][2])**2)-1,0) for b in('bp','rp')])) for _,d in O]
    O=[o for o,s in zip(O,sn) if s>2]
    if not O:return m,None
    g=np.unique([round(o[0]) for o in O]);g=sorted(g,key=lambda G:-sum(s for o,s in zip(O,sn) if round(o[0])==G))[:5];J=np.zeros((len(cls),len(zs)));base=0
    for G in g:
        Y,E,R,B=stack([o for o in O if round(o[0])==G]);b=min(lin(Y,E,R,B,bbf(t_),2)[0] for t_ in(4000,5000,6000,8000,10000,15000));sc=max(1,np.sqrt(b/(len(Y)-5-B.shape[1])));base+=b/sc**2
        Bq=np.linalg.qr(B/E[:,None])[0];D=Y/E/sc;D=D-Bq@(Bq.T@D);D2=D@D;Rw=R/E[:,None];Rw=Rw-Bq@(Bq.T@Rw);K=np.full(J.shape,1e9)
        for tt in TT:
            h=tt[5];k=np.where(np.isfinite(h))[0]
            if gr[k[-1]]<760 or gr[k[0]]>430:continue
            h2=h.copy();h2[:k[0]]=np.nanmedian(h[k[0]:k[0]+20]);h2[k[-1]+1:]=np.nanmedian(h[k[-1]-20:k[-1]]);ic=cls.index(C[tt[0]])
            for iz,z in enumerate(zs):
                f=np.interp(cen/(1+z),gr,h2);q=np.linalg.qr(Rw@np.array([f,f*u,f*u*u]).T)[0];K[ic,iz]=min(K[ic,iz],D2-((q.T@D)**2).sum())
        J+=K
    G0=J.min(0);j=G0.argmin();return m,(len(g),base-G0.min(),zs[j],G0[abs(zs-z0).argmin()]-G0.min(),G0[abs(zs-.172).argmin()]-G0.min(),sorted(zip(J.min(1).round(0),cls))[:3])
if __name__=='__main__':
    from astropy.coordinates import SkyCoord
    B=[r for r in csv.DictReader(open('bts.csv')) if r.get('redshift') not in('','-',None)]
    have={os.path.basename(f)[:-8] for f in glob.glob('gctl/*.votable') if os.path.getsize(f)>5000}
    A=[r for r in csv.DictReader(open('alerts.csv',encoding='utf8')) if r['#Name'] in have]
    b=SkyCoord([r['RA'] for r in B],[r['Dec'] for r in B],unit=('hourangle','deg'));a=SkyCoord([float(r[' RaDeg']) for r in A],[float(r[' DecDeg']) for r in A],unit='deg')
    i,d,_=a.match_to_catalog_sky(b);M=[(A[k]['#Name'],B[i[k]]['type'],float(B[i[k]]['redshift']),float(A[k][' AlertMag'])) for k in range(len(A)) if d[k].arcsec<2];print(len(M),"controls")
    with ProcessPoolExecutor(3) as p:
        for m,r in p.map(go,M):
            if r:print(*m,'| ep',r[0],'improve',round(r[1]),'zfit',r[2],'dchi2(true)',round(r[3],1),'(.172)',round(r[4]),[(float(a),b) for a,b in r[5]],flush=True)
