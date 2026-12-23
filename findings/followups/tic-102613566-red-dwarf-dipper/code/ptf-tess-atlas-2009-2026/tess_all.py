"""TESS full-frame cutouts, all sectors: flux change at the star (e/s) from difference images, with rotated control positions.
usage: tess_all.py <n common modes>. Method as described in the README; out-of-dip cadences are found iteratively."""
import numpy as np,pandas as pd,glob,sys,re
from scipy.special import erf
from astropy.io import fits;from astropy.wcs import WCS
NC=int(sys.argv[1]) if len(sys.argv)>1 else 6
MASK={19:[(58819.3,58836.3)],59:[(59920.5,59929.5)]}   # intervals never used to learn the common modes (dips known from ATLAS and ZTF)
yy,xx=np.mgrid[:21,:21];sig=.80
def prf(p):
    g=lambda a,c:.5*(erf((a+.5-c)/sig/2**.5)-erf((a-.5-c)/sig/2**.5));return g(xx,p[0])*g(yy,p[1])
def load(f):
    h=fits.open(f);t=h[1].data;w=WCS(h[2].header);X=lambda ra,de:np.array([float(v) for v in w.all_world2pix(ra,de,0)])
    T=t["TIME"]+56999.5;F=t["FLUX"].astype(float);ok=(t["QUALITY"]==0)&np.isfinite(T)&np.isfinite(F).all((1,2));T,F=T[ok],F[ok]
    b=np.floor(T*48).astype(int);u,i=np.unique(b,return_inverse=True)
    if len(T)>3000:F=np.array([np.median(F[i==j],0) for j in range(len(u))]);T=np.array([T[i==j].mean() for j in range(len(u))])
    return T,F,X(61.534262,67.98155),X(61.534868,67.971879)
def run(f,nc=NC,inject=None,extra=()):
    s=int(re.search(r"-s(\d+)",f)[1]);T,F,S,B=load(f) if isinstance(f,str) else f
    return reduce(T,F,S,B,s,nc,inject,extra)
def reduce(T,F,S,B,s,nc,inject=None,extra=()):
    bg=np.median(np.sort(F.reshape(len(F),-1),1)[:,:90],1);k=bg<1.5*np.median(bg);T,F,bg=T[k],F[k],bg[k];F=F.copy()
    if inject is not None:F+=(inject(T)[:,None,None])*prf(S)
    q=np.ones(len(T),bool)
    for a,b in list(MASK.get(s,[]))+list(extra):q&=(T<a)|(T>b)
    G=F-bg[:,None,None];M=np.median(G[q],0);D=G-M;far=np.hypot(xx-S[0],yy-S[1])>4.5
    U=D[:,far]/np.sqrt(M[far].clip(20)+100);u,sv,v=np.linalg.svd(U-U[q].mean(0),full_matrices=False);C=np.c_[np.ones(len(T)),u[:,:nc]*sv[:nc]]
    d=S-B;rot=lambda a:B+np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])@d
    P=dict(star=S,rot90=rot(np.pi/2),rot180=rot(np.pi),rot270=rot(-np.pi/2));DD=D.reshape(len(T),-1);O={}
    for n,p in P.items():
        qq=q.copy()
        for it in range(4):
            R=(DD-C@np.linalg.lstsq(C[qq],DD[qq],rcond=None)[0]).reshape(D.shape);m=np.hypot(xx-p[0],yy-p[1])<3.2
            A=np.array([prf(p)[m],prf(B)[m],np.ones(m.sum()),(xx-p[0])[m],(yy-p[1])[m]]).T;W=1/np.sqrt(M[m].clip(20)+130);y=np.linalg.lstsq(A*W[:,None],(R[:,m]*W).T,rcond=None)[0][0]
            sd=1.4826*np.median(abs(y[qq]-np.median(y[qq])));qq=q&(abs(y-np.median(y[qq]))<4*sd)
        O[n]=y
    return pd.DataFrame(dict(mjd=T,**O))
if __name__=="__main__":
    A=[]
    for f in sorted(glob.glob("tess/*.fits")):
        s=int(re.search(r"-s(\d+)",f)[1]);d=run(f);d["sector"]=s;A.append(d);b=d.assign(n=np.floor(d.mjd*4)/4).groupby("n");m=b[["star","rot90","rot180","rot270"]].median();c=b.size();m=m[c>=6]
        sc=1.4826*(m-m.median()).abs().median();print(s,"MJD %.1f-%.1f"%(d.mjd.min(),d.mjd.max()),"cad",len(d),"6-h scatter",sc.round(2).to_dict(),"min",m.min().round(1).to_dict(),"at",m.star.idxmin())
        if s!=19:print(m[m.star<-3.5*sc.star].round(1).to_string())
    pd.concat(A).to_csv(f"tess_nc{NC}.csv",index=False)
