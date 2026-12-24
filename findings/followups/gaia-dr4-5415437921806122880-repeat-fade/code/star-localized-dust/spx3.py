"""SPHEREx: colour-regressed photosphere from field stars, tied to quiescent Gaia G; leave-one-out controls; neighbours of the star; daily match"""
import pandas as pd,numpy as np,json
d=pd.read_csv("spx_phot.csv");d=d[np.isfinite(d.f)&np.isfinite(d.lam)&(d.chi<8)]
C=pd.read_csv("irsa_catwise_2020.csv");C["sep"]=np.hypot((C.ra-152.4021661)*np.cos(np.radians(43.375)),C.dec+43.3750749)*3600;C=C[C.w1mpro<18.0].sort_values("sep").reset_index(drop=True);g=pd.read_csv("cone.csv")
G,BR={},{}
for s in d.star.unique():
    j=np.hypot((g.ra-C.ra[s])*.727,g.dec-C.dec[s]).idxmin();G[s],BR[s]=g.g[j],g.bp[j]-g.rp[j]
G[0],BR[0]=16.017,1.081  # quiescent values, Gaia DR4 epochs after 2018.3
ctl=[s for s in G if s and .75<BR[s]<1.55 and (d.star==s).sum()>130 and s!=101]
d["ep"]=np.select([d.mjd<60900,d.mjd<61100],[0,1],2);E=["2025.33-2025.45","2025.90-2026.01","2026.35-2026.48"]
gr=np.geomspace(.74,5.0,70);ed=np.array([.73,.85,1.0,1.15,1.35,1.6,1.9,2.3,2.7,3.2,3.7,4.2,4.6,5.02]);cen=np.sqrt(ed[:-1]*ed[1:])
d["y"]=d.f*10**(.4*d.star.map(G));d["re"]=np.hypot(d.e/abs(d.f).clip(lower=1),.03)
def fit(use):
    """for each wavelength node: log flux/G flux linear in BP-RP, robust, weighted; local in ln(lambda) with slope"""
    x=d[d.star.isin(use)&(d.y>0)&(d.f>3*d.e)];b=x.star.map(BR).values-1.081;L=np.log(x.lam.values);y=np.log(x.y.values);w0=1/x.re.values;P=[]
    for l in gr:
        dl=L-np.log(l);w=w0*np.exp(-.5*(dl/.035)**2);k=w>w.max()*1e-3;A=np.c_[np.ones(k.sum()),b[k],dl[k]];ww=w[k].copy();yy=y[k]
        for _ in range(6): c=np.linalg.lstsq(A*ww[:,None],yy*ww,rcond=None)[0];r=yy-A@c;s=1.48*np.median(abs(r));ww=w[k]/np.sqrt(1+(r/(2*s))**2)
        P.append(c[:2])
    P=np.array(P);x=d[d.star.isin(use)&np.isfinite(d.y)];b=x.star.map(BR).values-1.081;L=np.log(x.lam.values)   # second pass in linear flux: no positivity cut
    m0=np.exp(np.interp(L,np.log(gr),P[:,0])+b*np.interp(L,np.log(gr),P[:,1]));rr=x.y.values/m0;w0=1/np.hypot(x.e.values*10**(.4*x.star.map(G).values)/m0,.03);Q=P.copy()
    for n,l in enumerate(gr):
        dl=L-np.log(l);w=w0*np.exp(-.5*(dl/.05)**2);k=w>w.max()*1e-3;A=np.c_[np.ones(k.sum()),b[k]];ww=w[k].copy()
        for _ in range(6): c=np.linalg.lstsq(A*ww[:,None],rr[k]*ww,rcond=None)[0];z=abs(rr[k]-A@c)*w0[k];ww=w[k]/np.sqrt(1+(z/4)**2)
        Q[n,0]+=np.log(c[0]);Q[n,1]+=c[1]/c[0]
    return Q
def rel(s,use):
    P=fit(use);z=d[d.star==s].copy();l=np.log(z.lam);m=np.exp(np.interp(l,np.log(gr),P[:,0])+(BR[s]-1.081)*np.interp(l,np.log(gr),P[:,1]));z["r"]=z.y/m;z["er"]=np.hypot(z.e*10**(.4*G[s])/m,.03*z.r);return z
def tab(z):
    o={};b=np.digitize(z.lam,ed)-1
    for e in range(3):
        for i in range(len(cen)):
            q=z[(b==i)&(z.ep==e)]
            if len(q)<2: continue
            q=q[abs(q.r-q.r.median())<=4*q.er];w=1/q.er**2;m=(q.r*w).sum()/w.sum();c=((q.r-m)**2*w).sum()/max(1,len(q)-1);o[e,i]=(m,w.sum()**-.5*max(1,c**.5),len(q))
    return o
if __name__=="__main__":
    print("controls",len(ctl),[(int(s),round(G[s],2),round(BR[s],2)) for s in ctl])
    Z=rel(0,ctl);T=tab(Z);K={s:tab(rel(s,[u for u in ctl if u!=s])) for s in ctl};rows=[]
    for i in range(len(cen)):
        cc=[s for s in ctl if sum((e,i) in K[s] for e in range(3))>1];c=np.array([np.mean([K[s][e,i][0] for e in range(3) if (e,i) in K[s]]) for s in cc]);sy=1.48*np.median(abs(c-np.median(c)));v=np.concatenate([[K[s][e,i][0]/a-1 for e in range(3) if (e,i) in K[s]] for s,a in zip(cc,c)])
        r=[round(cen[i],3)]
        for e in range(3): r+=[round(T[e,i][0],3),round(T[e,i][1],3)]
        r+=[len(cc),round(np.median(c),3),round(sy,3),round(1.48*np.median(abs(v)),3)];rows.append(r)
    R=pd.DataFrame(rows,columns=["lam","r2025.4","e1","r2026.0","e2","r2026.4","e3","n_controls","controls_median","controls_star_to_star","controls_epoch_scatter"]);print(R.to_string());R.to_csv("spherex_ratio.csv",index=False);Z[["mjd","lam","dlam","f","e","r","er","ep"]].to_csv("spx_target_rel.csv",index=False)
