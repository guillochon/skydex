"""Which star? For each SPHEREx cutout: free centroid of the target; fluxes of the star's Gaia/CatWISE neighbours fitted together."""
import glob,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from spxphot import psf,RGI,fits,WCS,BAD
from scipy.optimize import least_squares
S=np.array([[0,0],[-7.36,-4.1],[-6.07,8.80],[-8.1,13.53],[1.0,-16.66],[14.6,-13.0]]) # E,N arcsec
def do(fn):
    h=fits.open(fn);hd=h["IMAGE"].header;I=h["IMAGE"].data.astype(float);V=h["VARIANCE"].data.astype(float);w=WCS(hd);ra=152.40215+S[:,0]/3600/.7269;de=-43.375075+S[:,1]/3600;X,Y=w.all_world2pix(ra,de,0)
    W=h["WCS-WAVE"].data;L=RGI((W["Y"][0].astype(float),W["X"][0].astype(float)),W["VALUES"][0][...,0],bounds_error=False,fill_value=np.nan)((Y[0]+2-hd["CRPIX2A"],X[0]+2-hd["CRPIX1A"]))
    E=h["EPSF"].data["EPSF"][0];o=h["EPSF"].header["OVSMPX"];i,j=int(round(X[0])),int(round(Y[0]));r=4
    if i<r or j<r or i+r>=I.shape[1] or j+r>=I.shape[0]: return
    s=(slice(j-r,j+r+1),slice(i-r,i+r+1));im,v=I[s],V[s];g=((h["FLAGS"].data[s]&BAD)==0)&np.isfinite(im)&(v>0);n=2*r+1;yy,xx=np.mgrid[0:n,0:n]
    if (g&(np.hypot(xx-r,yy-r)<1.5)).sum()<8: return
    sg=np.sqrt(v[g]+(.03*np.clip(im[g]-np.median(im[g]),0,None))**2)
    def lin(dx,dy):
        M=[psf(E,o,X[0]-i+r+dx,Y[0]-j+r+dy,n,n)]+[psf(E,o,X[k]-i+r,Y[k]-j+r,n,n) for k in range(1,len(S))]+[np.ones((n,n)),(xx-r)/n,(yy-r)/n];A=np.array([m[g] for m in M]).T/sg[:,None];b=im[g]/sg;p=np.linalg.lstsq(A,b,rcond=None)[0];return p,b-A@p,A
    p,_,A=lin(0,0);c=np.sqrt(np.diag(np.linalg.pinv(A.T@A)));z=least_squares(lambda q:lin(*q)[1],[0.,0.],diff_step=.05,x_scale=.2);C=np.linalg.pinv(z.jac.T@z.jac)
    q=w.all_pix2world([[X[0],Y[0]],[X[0]+z.x[0],Y[0]+z.x[1]]],0);return (hd["MJD-AVG"],float(L),*(p[:6]),*(c[:6]),(q[1,0]-q[0,0])*2616.8,(q[1,1]-q[0,1])*3600,np.sqrt(C[0,0]+C[1,1])/1.414*6.15)
if __name__=="__main__":
    with ProcessPoolExecutor(3) as P: R=[r for r in P.map(do,sorted(glob.glob("spx/*_cut.fits")),chunksize=16) if r]
    d=pd.DataFrame(R,columns=["mjd","lam"]+[f"f{i}" for i in range(6)]+[f"e{i}" for i in range(6)]+["dE","dN","ec"]);d.to_csv("spx_nb.csv",index=False)
    for lo,hi in((.74,1.35),(1.35,2.4),(2.4,3.7),(3.7,4.3),(4.3,5.02)):
        q=d[d.lam.between(lo,hi)&(d.ec<3)];w=1/(q.ec**2+.3**2);print(lo,hi,len(q),"centroid E %.2f N %.2f +- %.2f"%((q.dE*w).sum()/w.sum(),(q.dN*w).sum()/w.sum(),max(w.sum()**-.5,1.25*1.48*np.median(abs(q.dE-q.dE.median()))/len(q)**.5)))
    d["ep"]=np.select([d.mjd<60900,d.mjd<61100],[0,1],2)
    for lo,hi in((.74,1.0),(1.0,1.35),(3.7,5.02)):
        for k,n in((0,"star"),(2,"10.7in red"),(3,"15.4in G16.85"),(4,"16.8in G17.10")):
            r=[]
            for e in range(3):
                q=d[d.lam.between(lo,hi)&(d.ep==e)];w=1/(q[f"e{k}"]**2+(.04*q[f"f{k}"].median())**2);r.append("%.3f+-%.3f"%((q[f"f{k}"]*w).sum()/w.sum()*1e0,w.sum()**-.5))
            print(lo,hi,n,r)
