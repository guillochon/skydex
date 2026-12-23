"""Partly masked frames: fit the star with whatever pixels are valid, then copy the star's own mask pattern onto every comparison star in the same frame and repeat the fit; also shift the star's flux loss."""
import glob,numpy as np,pandas as pd,sys
from astropy.io import fits
from forced import *
import forced
def fit(img,x,y,p,pix,tot,fwhm,mask=None):
    hh=int(np.ceil(max(2.2*fwhm,3)/pix));s=stamp(img,x+p[4],y+p[5],hh)
    if s is None: return None
    q=np.isfinite(s[0]);q0=q.copy()
    if mask is not None: q=q&mask
    m=moffat(p[:4],s[1],s[2])/tot;A=np.c_[m[q],np.ones(q.sum())];d=s[0][q];c,*_=np.linalg.lstsq(A,d,rcond=None);r=d-A@c;sg=1.4826*np.median(abs(r-np.median(r)));C=np.linalg.inv(A.T@A)
    return c[0],sg*np.sqrt(C[0,0]),q,(m*q).sum()/m.sum(),q0.mean()
raw=pd.read_csv("ps1_raw.csv")
_ls=forced.least_squares
def run(f):
    H=fits.getheader(f);d=fits.getdata(f).astype(float)
    for k in list(H):
        if k.startswith("PC00"): del H[k]
    box={}
    def cap(*a,**k): r=_ls(*a,**k);box["p"]=r.x;return r
    forced.least_squares=cap;R=measure(d,WCS(H),H["MJDX"],.25)
    if R is None: return None
    T,fw,n,off=R;p=box["p"];mg=moffat(p[:4],*np.meshgrid(np.arange(-60,61),np.arange(-60,61)));tot=mg.sum()
    ra,de=positions(H["MJDX"]);x,y=WCS(H).all_world2pix(ra,de,0);i0=int(np.where(G.source_id==SID)[0][0])
    S=fit(d,x[i0],y[i0],p,.25,tot,fw);out=[]
    for _,t in T[T.iso&(T["cov"]>.98)&(T.vf!="VARIABLE")].iterrows():
        i=int(t.i);c=fit(d,x[i],y[i],p,.25,tot,fw,mask=S[2]);u=fit(d,x[i],y[i],p,.25,tot,fw)
        if c and u: out.append(dict(sid=t.sid,g=t.g,full=u[0],masked=c[0],emask=c[1],efull=u[1]))
    return S,pd.DataFrame(out),fw,H["MJDX"]
if __name__=="__main__":
    b=sys.argv[1];keys=sys.argv[2:]
    B=raw[(raw.band==b)&raw.iso&(raw.vf!="VARIABLE")]
    quiet=B[((B.mjd<55640)|(B.mjd>56290))&(B["cov"]>.95)]
    # star's normal level relative to field stars, frame by frame -> reference ratios
    good=[f for f in quiet.file.unique() if ((raw.file==f)&(raw.sid==SID)&(raw["cov"]>.95)).any()]
    st=raw[(raw.sid==SID)].set_index("file")
    for k in keys:
        f=glob.glob(f"warps/*{k}*")[0];S,C,fw,mjd=run(f);C=C.set_index("sid");print(k,"mjd",round(mjd,2),"fwhm %.2f"%fw,"star flux %.0f +- %.0f, PSF-weighted coverage %.2f"%(S[0],S[1],S[3]))
        rel=[]
        for gf in good:
            q=quiet[quiet.file==gf].set_index("sid");j=q.index.intersection(C.index[(C.g<18.7)&(C.g>15)])
            if len(j)<5: continue
            z=np.median(C.full[j]/q.flux[j]);rel.append((S[0]/(st.flux[gf]*z),S[1]/(st.flux[gf]*z),st.err[gf]/st.flux[gf],len(j)))
        rel=np.array(rel);w=1/rel[:,2]**2;w=w/w.sum();r=1/np.sum(w/rel[:,0]);print("  star / normal = %.2f +- %.2f (this frame) ; per reference frame"%(r,r*S[1]/S[0]),rel[:,0].round(2),"ref err",rel[:,2].round(2),"nstars",rel[:,3])
        c=C[C.g<18.7];print("  mask control, bright: masked/full median %.3f sd %.3f n=%d"%(np.median(c.masked/c.full),1.4826*np.median(abs(c.masked/c.full-np.median(c.masked/c.full))),len(c)))
        z=(C.masked-C.full)/C.emask;print("  all comps: (masked-full)/err sd %.2f max|.| %.1f n=%d"%(z.std(),abs(z).max(),len(z)))
        # comps: masked flux relative to their own normal flux
        o=[]
        for sid,cc in C.iterrows():
            v=[]
            for gf in good:
                q=quiet[(quiet.file==gf)].set_index("sid")
                if sid in q.index:
                    j=q.index.intersection(C.index[(C.g<18.7)&(C.g>15)]);j=j[j!=sid]
                    if len(j)>=5: v.append(q.flux[sid]*np.median(C.full[j]/q.flux[j]))
            if len(v)>=2:
                nf=np.median(v)
                if .4<nf/(S[0]/r)<2.5: o.append((sid,cc.g,cc.masked/nf,cc.emask/nf))
        o=np.array([(a[1],a[2],a[3]) for a in o]);print("  similar-brightness comps, star's mask applied: rel flux",o[:,1].round(2),"median %.2f sd %.2f; formal %.2f"%(np.median(o[:,1]),o[:,1].std(),np.median(o[:,2])))
