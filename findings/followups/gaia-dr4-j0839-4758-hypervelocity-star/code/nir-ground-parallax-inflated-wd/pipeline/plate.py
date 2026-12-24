"""PSF-model the 1991 R plate (and 1979 I, 1976 B) around the target: free position for target + fixed neighbours; field-star controls."""
from phot import *
from scipy.optimize import least_squares
def plate(f,ep,s,fwhm):
    h=fits.open(f'dss/{f}.fits')[0];w=WCS(h.header);d=h.data.astype(float);x,y=w.world_to_pixel_values(*prop(ep))
    ok=(x>30)&(y>30)&(x<d.shape[1]-30)&(y<d.shape[0]-30);tr=cKDTree(np.c_[x,y]);R=6/s*1.
    i0=np.where(g['id']==TID)[0][0]
    # local astrometric tie from isolated stars
    P=[]
    for i in np.where(ok&(gm>15)&(gm<18.7))[0]:
        if len([j for j in tr.query_ball_point((x[i],y[i]),9/s) if gm[j]<gm[i]+3])>1:continue
        b=bkg(d,x[i],y[i],10/s,20/s)[0];c=cen(d-b,x[i],y[i],s=max(1.2,1.6/s))
        if np.isfinite(c[0]):P.append((x[i],y[i],*c))
    P=np.array(P);A=lambda X,Y:np.c_[np.ones(np.size(X)),np.atleast_1d(X)-x[i0],np.atleast_1d(Y)-y[i0]]
    k=np.ones(len(P),bool)
    for _ in range(8):
        C=np.linalg.lstsq(A(P[k,0],P[k,1]),P[k,2:]-P[k,:2],rcond=None)[0];r=P[:,2:]-P[:,:2]-A(P[:,0],P[:,1])@C;sg=1.4826*np.median(abs(r[k]),0);k=(abs(r)<3.5*sg).all(1)
    q=np.c_[x,y]+A(x,y)@C
    return d,q,s,sg*s,k.sum(),i0,w
def fit(d,q,i,s,free=True,h=9):
    """Gaussian model (free common width, flat bg) for every Gaia star within the box; star i has free position"""
    X,Y=q[i];n=int(round(h/s));ix,iy=int(round(X)),int(round(Y));c=d[iy-n:iy+n+1,ix-n:ix+n+1];yy,xx=np.mgrid[iy-n:iy+n+1,ix-n:ix+n+1]
    nb=[j for j in np.where((abs(q[:,0]-X)<n+3/s)&(abs(q[:,1]-Y)<n+3/s))[0] if j!=i and gm[j]<20.9]
    def des(p):
        w=abs(p[2])+.3;pos=[(X+p[0],Y+p[1])]+[tuple(q[j]) for j in nb]
        M=[np.ones(c.size)]+[np.exp(-(((xx-a)**2+(yy-b)**2)/2/w**2)).ravel() for a,b in pos];return np.array(M).T
    def res(p):
        M=des(p);k=np.linalg.lstsq(M,c.ravel(),rcond=None)[0];return M@k-c.ravel()
    o=least_squares(res,[0,0,1.6/s],x_scale=[.3,.3,.3],max_nfev=60);M=des(o.x);k=np.linalg.lstsq(M,c.ravel(),rcond=None)[0];r=res(o.x)
    M0=np.delete(M,1,1);k0=np.linalg.lstsq(M0,c.ravel(),rcond=None)[0];r0=M0@k0-c.ravel()
    return o.x[0]*s,o.x[1]*s,k[1],r.std(),(r0**2).sum()-(r**2).sum(),o.x[2]*s*2.355
if __name__=='__main__':
    for f,ep,s in(('eso_2r',1991.104,1.01),('eso_2i',1979.175,1.01),('eso_1b',1976.991,1.70)):
        d,q,s,sg,n,i0,w=plate(f,ep,s,3);t=fit(d,q,i0,s);print(f,'tie rms',sg,n,'target dx,dy(") %.2f %.2f amp %.0f resid sd %.0f amp/sd %.1f fwhm %.1f'%(t[0],t[1],t[2],t[3],t[2]/t[3],t[5]))
        key=gm if '1b' not in f else g['phot_bp_mean_mag'];tr=cKDTree(q);C=[]
        for i in np.where((abs(key-key[i0])<.25)&(np.arange(len(gm))!=i0))[0]:
            if not(40<q[i,0]<d.shape[1]-40 and 40<q[i,1]<d.shape[0]-40):continue
            if tr.query(q[i],k=2)[0][1]*s<3.5:continue
            C.append(fit(d,q,i,s))
        C=np.array(C);off=np.hypot(C[:,0],C[:,1]);print('  controls n',len(C),'amp med %.0f'%np.median(C[:,2]),'frac within 1": %.2f 1.5": %.2f'%((off<1).mean(),(off<1.5).mean()),'sd(within1.5) dx %.2f dy %.2f'%tuple(C[off<1.5][:,:2].std(0)))
        rng=np.random.default_rng(2);B=[]
        while len(B)<150:
            p=rng.uniform(45,min(d.shape)-45,2)
            if tr.query(p)[0]*s<3.5:continue
            q2=np.vstack([q,p]);globals()['gm']=np.append(gm[:len(q)],20.1);B.append(fit(d,q2,len(q),s))
        globals()['gm']=gm[:len(q)];B=np.array(B);ob=np.hypot(B[:,0],B[:,1]);tt=np.hypot(t[0],t[1])
        print('  blank: frac amp>=target & offset<=max(target,1") %.3f'%(((B[:,2]>=t[2])&(ob<max(tt,1))).mean()))
