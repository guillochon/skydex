"""All plates -> plates.csv. mag scale: Gaia BP + colour term fitted per plate; 'dB' = fainter than Gaia BP 2019 bright state (15.92)"""
import sys,glob,os,pandas as pd,numpy as np
from concurrent.futures import ProcessPoolExecutor
from plphot import *
BR,BC=15.92,1.63
nb=int(np.argmin(abs(G.g-15.8553)+10*(G.sep>9)))
def one(f):
    try:
        t=measure(f)
        if t is None: return
        o,ft,et,F,I,P,n,res,W=t;fin=np.isfinite(F).all(1);F=F[fin];I=I[fin];b=G.bpx.values[I];c=G.c.values[I]-1.3;k=(F[:,0]>3*F[:,1])&(F[:,0]>0)&(G.bp.notna().values[I]);I0=I
        # inverse calibration: log flux as a function of magnitude, colour, position (avoids selection bias at the limit)
        def D_(b,c,xx,yy): u=b-16;return np.c_[np.ones_like(u),u,u**2,c,xx/500,yy/500]
        # calibrate in flux using asinh to keep negative/low fluxes
        s0=np.median(F[:,1])*3;A=np.arcsinh(F[:,0]/s0);M=D_(b,c,X[I],Y[I]);g=np.ones(len(I),bool)
        for _ in range(8): p=np.linalg.lstsq(M[g],A[g],rcond=None)[0];r=A-M@p;sg=1.4826*np.median(abs(r[g]-np.median(r[g])));g=abs(r)<3*sg
        def mag(fl,ci,xi,yi):
            grid=np.arange(13.5,19,.01);v=D_(grid,np.full(len(grid),ci-1.3),np.full(len(grid),xi),np.full(len(grid),yi))@p;j=np.argmax(np.gradient(v)>0) if (np.gradient(v)>0).any() else len(v)-1
            m=np.argmin(v);v=v[:m+1];gg=grid[:m+1];a=np.arcsinh(fl/s0);return gg[np.argmin(abs(v-a))] if a>v.min() else np.nan,gg[-1]
        mt,mm=mag(ft,BC,0,0);fn,en,_,_=scene(o,nb,P);mn,_=mag(fn,G.c[nb],X[nb],Y[nb])
        # controls: residual magnitude of similar-colour stars at two brightness levels
        out={}
        for nm,lo,hi in(("b",15.5,16.4),("f",16.5,17.4)):
            q=[i for i in range(len(I)) if lo<b[i]<hi and 1.35<G.c[I[i]]<1.95];z=np.array([mag(F[i,0],G.c[I[i]],X[I[i]],Y[I[i]])[0]-b[i] for i in q]);z=z[np.isfinite(z)];out["n"+nm]=len(z);out["med"+nm]=np.median(z) if len(z) else np.nan;out["sd"+nm]=1.4826*np.median(abs(z-np.median(z))) if len(z) else np.nan
        # flux percentile among same-colour stars of BP 15.6-16.2 (bright) and expected flux at bright and at +1, +2 mag
        ex=[float(np.sinh((D_(np.array([BR+d]),np.array([BC-1.3]),np.array([0.]),np.array([0.]))@p)[0])*s0) for d in(0,.5,1,1.5,2,2.5,3)]
        return dict(plate=o["name"],yr=o["r"].yr,lim=o["r"].limiting_mag_local,pipe=o["r"].magcal_magdep,npsf=n,ast=round(max(o["ast"]),2),flux=ft,eflux=et,snr=ft/et,mag=mt,nbr=mn-G.bp[nb],**{f"e{int(10*d)}":v for d,v in zip((0,.5,1,1.5,2,2.5,3),ex)},**out)
    except Exception as e: return dict(plate=os.path.basename(f),err=repr(e)[:80])
if __name__=="__main__":
    try: import psutil;psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    except Exception: pass
    fs=sorted(glob.glob(sys.argv[1]));print(len(fs))
    with ProcessPoolExecutor(3) as ex: R=[r for r in ex.map(one,fs) if r]
    d=pd.DataFrame(R).sort_values("yr");d["fainter"]=d.mag-BR;d.to_csv(sys.argv[2],index=False);pd.set_option("display.width",250);pd.set_option("display.max_columns",40);print(d.round(2).to_string())
