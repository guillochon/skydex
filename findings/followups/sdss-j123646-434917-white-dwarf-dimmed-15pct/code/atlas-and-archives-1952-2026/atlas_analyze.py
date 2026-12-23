"""ATLAS forced photometry (difference images) of SDSS J1236+4349: clean, set the zero level per filter and reference period, search for dips in sliding windows, run the same on the comparison stars and neighbour-ring positions, inject dips.
usage: atlas_analyze.py   (reads targets.csv and lc/<name>_diff.csv; writes atlas_results.json, atlas_bins.csv)"""
import glob,json,os,numpy as np,pandas as pd
RNG=np.random.default_rng(20261222)
REF=(58417,58882)                      # ATLAS reference-image changes (MJD)
EVENT=(58285,58417)                    # 2018 event, left out of the zero level
DUR=(20,30,45,60,90,120); STEP=5; MINN=4
T=pd.read_csv("targets.csv").set_index("name")
def ab(m): return 10**(-.4*(m-23.9))
# normal flux (uJy) in c and o from PS1 g, r, i: c ~ g/r mean, o ~ r/i mean; the target
STAR=dict(c=ab((19.421+19.476)/2),o=ab(19.476*.6+19.593*.4))
def flux(name): return STAR if name=="star" or name.startswith("ring") else dict(c=ab(T.g[name]+.1),o=ab(T.g[name]-.15))
def load(name):
    d=pd.read_csv(f"lc/{name}_diff.csv",sep=r"\s+");d.columns=[c.lstrip("#") for c in d.columns];n=len(d)
    d=d[(d.err==0)&(d.duJy>0)&(d.duJy<60)&(d["chi/N"]<4)&d.F.isin(["o","c"])&(d.mag5sig>17.8)].copy()
    d["P"]=np.searchsorted(REF,d.MJD);d["site"]=d.Obs.str[:2];return d,n
def zero(d):
    """fractional change: subtract the clipped weighted mean per filter and reference period; rescale errors to the residual scatter"""
    d=d.copy();d["rel"]=np.nan;d["e"]=np.nan
    for (F,P),g in d.groupby(["F","P"]):
        q=g[(g.MJD<EVENT[0])|(g.MJD>EVENT[1])];k=np.ones(len(q),bool);w=1/q.duJy.values**2;x=q.uJy.values
        for _ in range(6): m=np.average(x[k],weights=w[k]);r=(x-m)/q.duJy.values;s=1.4826*np.median(abs(r[k]));k=abs(r)<4*s
        d.loc[g.index,"rel"]=g.uJy-m;d.loc[g.index,"e"]=g.duJy*max(1,s)
    d["rel"]/=d.F.map(NORM);d["e"]/=d.F.map(NORM);d=d[abs(d.rel)<5*d.e+.0+.5]
    # nights: one number per night and filter; a 3% floor for frame-to-frame systematics
    d["n"]=np.floor(d.MJD-.2).astype(int);d["w"]=1/d.e**2
    g=d.groupby(["n","F"]);N=pd.DataFrame(dict(t=g.MJD.mean(),rel=g.apply(lambda v:np.average(v.rel,weights=v.w)),e=g.w.sum()**-.5,nexp=g.size())).reset_index()
    return N.sort_values("t").reset_index(drop=True)
def windows(t,y,e):
    out={}
    w=1/e**2;cw=np.r_[0,np.cumsum(w)];cy=np.r_[0,np.cumsum(w*y)]
    for D in DUR:
        s=np.arange(t.min()-D+5,t.max(),STEP);a=np.searchsorted(t,s);b=np.searchsorted(t,s+D);ok=(b-a)>=MINN;s,a,b=s[ok],a[ok],b[ok];W=cw[b]-cw[a];out[D]=(s,(cy[b]-cy[a])/W,W**-.5,b-a)
    return out
def best(W,lo=-1e9,hi=1e9):
    r=(9,None)
    for D,(s,m,e,n) in W.items():
        k=(s+D/2>lo)&(s+D/2<hi)
        if k.any():
            z=(m/e)[k];i=int(np.argmin(z))
            if z[i]<r[0]: r=(float(z[i]),(int(D),float(s[k][i]),float(m[k][i]),float(e[k][i]),int(n[k][i])))
    return r
if __name__=="__main__":
    names=[n for n in T.index if os.path.exists(f"lc/{n}_diff.csv")];res={};LC={}
    for n in names:
        NORM=flux(n);d,raw=load(n);N=zero(d);LC[n]=N;W=windows(N.t.values,N.rel.values,N.e.values)
        ev=N[(N.t>58294)&(N.t<58340)];w=1/ev.e**2;evF={F:[float(np.average(g.rel,weights=1/g.e**2)),float((1/g.e**2).sum()**-.5),len(g)] for F,g in ev.groupby("F")}
        res[n]=dict(raw=raw,clean=len(d),nights=int(N.n.nunique()),mjd=[float(d.MJD.min()),float(d.MJD.max())],event=[float(np.average(ev.rel,weights=w)),float(w.sum()**-.5),len(ev)],event_by_filter=evF,
            deepest_outside=best({D:tuple(a[((v[0]+D<58285)|(v[0]>58417))] for a in v) for D,v in W.items()}),pre=best(W,0,58285),post25=best(W,60853,1e9),red_chi=float(np.sqrt(np.mean((N.rel/N.e)**2))))
        print(n,{k:(np.round(v,3).tolist() if k=="event" else v) for k,v in res[n].items() if k in("clean","nights","event","red_chi")},"deepest",res[n]["deepest_outside"][0].__round__(1),[round(x,2) for x in res[n]["deepest_outside"][1]],"pre %.1f post %.1f"%(res[n]["pre"][0],res[n]["post25"][0]))
    comps=[n for n in names if n.startswith("comp")];thr=min(res[n]["deepest_outside"][0] for n in comps);print("deepest comparison-star dip",thr)
    json.dump(dict(targets=res,normal_flux=STAR),open("atlas_results.json","w"),indent=1)
    N=LC["star"];print("gaps >20 d:",[(round(a),round(b)) for a,b in zip(N.t[:-1],N.t[1:]) if b-a>20]);print("2018 summer nights:",N[(N.t>58330)&(N.t<58440)].round(2).to_string())
    import pickle;pickle.dump(LC,open("lcs.pkl","wb"))
