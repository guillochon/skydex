"""Wide DSS cut-outs (50') with Gaia blue stars as same-colour controls. Density calibrated against magnitudes predicted from Gaia (Riello et al. 2021 relations), so no colour term is extrapolated; blue control stars then give the residual offset and scatter."""
import os,io,sys,json,requests,numpy as np,pandas as pd,warnings
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from getgaia import S
warnings.simplefilter("ignore")
V=("poss2ukstu_blue","poss2ukstu_red","poss2ukstu_ir")
def get(a):
    k,v=a
    if v=="gaia":
        f=f"gaiaw_{k}.csv"
        if os.path.exists(f): return
        r=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=f"select source_id,ra,dec,pmra,pmdec,parallax,parallax_over_error as plxsn,phot_g_mean_mag as g,phot_bp_mean_mag as bp,phot_rp_mean_mag as rp,phot_variable_flag as vf from gaiadr3.gaia_source where 1=contains(point(ra,dec),circle({S[k][0]},{S[k][1]},0.62)) and phot_g_mean_mag<21"),timeout=80);open(f,"w").write(r.text);return
    f=f"dss/W{k}_{v}.fits"
    if os.path.exists(f): return
    r=requests.get("https://archive.stsci.edu/cgi-bin/dss_search",params=dict(v=v,r=S[k][0],d=S[k][1],e="J2000",h=55,w=55,f="fits",c="none"),timeout=90)
    if r.content[:6]==b"SIMPLE": open(f,"wb").write(r.content)
    else: print(k,v,"no plate")
def meas(k,v):
    H=fits.open(f"dss/W{k}_{v}.fits");h=H[0].header;im=H[0].data.astype(float);w=WCS(h);do=h["DATE-OBS"][:10];dt=(Time(do).mjd-57388.5)/365.25;G=pd.read_csv(f"gaiaw_{k}.csv");c=G.bp-G.rp;G["col"]=c
    G["m"]=G.g-(0.2199-0.6365*c-0.1548*c**2+0.0064*c**3 if "blue" in v else -0.02275+0.3961*c-0.1243*c**2-0.01396*c**3+0.003775*c**4 if "red" in v else 0.01753+0.76*c-0.0991*c**2)
    G["r0"]=G.ra+G.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(G.dec));G["d0"]=G.dec+G.pmdec.fillna(0)*dt/3.6e6;x,y=w.all_world2pix(G.r0,G.d0,0);pix=67.2*h.get("XPIXELSZ",15)/1000;n=int(14/pix)+1;yy,xx=np.mgrid[-n:n+1,-n:n+1]
    def ap(a,b):
        i,j=int(round(a)),int(round(b))
        if i<n+2 or j<n+2 or i>=im.shape[1]-n-2 or j>=im.shape[0]-n-2: return np.nan,np.nan
        s=im[j-n:j+n+1,i-n:i+n+1];d=np.hypot(xx+i-a,yy+j-b)*pix;q=s[(d>8)&(d<13)];m=np.median(q);g=1.4826*np.median(abs(q-m));return (s[d<3]-m).sum(),1.5*g*np.sqrt((d<3).sum())
    A=np.array([ap(a,b) for a,b in zip(x,y)]);G["f"],G["fe"]=A.T;X=np.c_[(G.ra-S[k][0])*np.cos(np.radians(S[k][1])),G.dec-S[k][1]]
    from scipy.spatial import cKDTree
    t=cKDTree(X);nn=t.query(X,2)[0][:,1]*3600;tg=np.hypot(*X.T)*3600<1.5;tg&=(abs(G.g-(18.47 if k=="A" else 18.69))<.1).values
    ok=(nn>9)&(G.f/G.fe>3)&(G.vf!="VARIABLE")&~tg;F=lambda d:np.c_[np.ones(len(d)),(l:=np.log10(d.f)-4),l**2,l**3,(d.ra-S[k][0]),(d.dec-S[k][1])]
    q=G[ok&G.m.between(16,20.5)&G.col.between(.5,2)];g=np.ones(len(q),bool)
    for _ in range(8): p=np.linalg.lstsq(F(q)[g],q.m[g],rcond=None)[0];r=(q.m-F(q)@p).values;s=1.4826*np.median(abs(r[g]-np.median(r[g])));g=abs(r)<3.5*s
    st=G[tg];m0=st.m.values[0];b=G[(nn>9)&(G.fe>0)&(G.vf!="VARIABLE")&~tg&(G.col<.45)&(abs(G.m-m0)<.8)].copy();b=b[b.f>0];b["d"]=F(b)@p-b.m;d=float((F(st)@p)[0]-m0);med=b.d.median();sd=1.4826*np.median(abs(b.d-med));wd=b[b.plxsn>5]
    return dict(star=k,survey=h.get("SURVEY"),date=do,predicted_mag=round(m0,2),snr=round(float((st.f/st.fe).values[0]),1),fainter_by_raw=round(d,2),blue_controls=len(b),blue_median=round(med,2),blue_scatter=round(sd,2),white_dwarf_controls=len(wd),wd_offsets=[round(z,2) for z in sorted(wd.d)],fainter_by=round(d-med,2),blue_max=round(b.d.max()-med,2),field_scatter=round(s,2))
if __name__=="__main__":
    with ThreadPoolExecutor(4) as p: list(p.map(get,[(k,v) for k in "AC" for v in V+("gaia",)]))
    R=[]
    for k in "AC":
        for v in V: R.append(meas(k,v));print(R[-1])
    json.dump(R,open("plates.json","w"),indent=1)
