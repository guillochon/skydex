import numpy as np,pandas as pd,json
from astropy.timeseries import LombScargle
from scipy.optimize import brentq
# TESS vs ASAS-SN, exposure-matched
a=pd.read_csv("asn/asassn_target_108650748_sub.csv",comment="#");a=a[(a.good_image==1)&(a.band=="g")&(a.jd>2460676)];R={"bG":.7455,"bk":.7387,"bo":.7839};a["fr"]=1+a.flux_mjy/a.camera.map(R);a["fe"]=a.flux_err_mjy/a.camera.map(R);a["m"]=a.jd-2400000.5
T=pd.read_csv("tess_lc.csv")
for s in(89,90,99,110):
    t=T[T.sector==s];V=[]
    for d,q in a[a.m.between(t.mjd.min(),t.mjd.max())].groupby(np.floor(a.m+.3)):
        k=abs(t.mjd-q.m.mean())<.12
        if k.any(): w=1/q.fe**2;V.append((q.m.mean(),(q.fr*w).sum()/w.sum(),w.sum()**-.5,t.rel[k].mean()))
    V=np.array(V);V=V[V[:,2]<.15];print(s,len(V),"corr %.2f"%np.corrcoef(V[:,1],V[:,3])[0,1]," ".join("%.1f:%.2f/%.2f"%(v[0],v[1],v[3]) for v in V))
    if len(V)>5: A=np.c_[V[:,1],np.ones(len(V))];c=np.linalg.lstsq(A,V[:,3],rcond=None)[0];print("  dF_TESS/dF_g %.2f (inverse regression %.2f)"%(c[0],1/np.linalg.lstsq(np.c_[V[:,3],np.ones(len(V))],V[:,1],rcond=None)[0][0]))
# red-noise test of 67.6 d
a=pd.read_csv("asassn_nightly.csv");q=a[(a.e<.15)&(a.f.between(-.2,1.6))&(a.d>60940)];f=np.linspace(1/200,.5,4000);t=q.d.values;p0=LombScargle(t,q.f-q.f.mean(),q.e).power(f).max();rng=np.random.default_rng(3);D=abs(t[:,None]-t[None])
for tau in(5,10,20):
    Lc=np.linalg.cholesky(.19**2*np.exp(-D/tau)+np.diag(q.e.values**2));m=[LombScargle(t,(y:=Lc@rng.standard_normal(len(t)))-y.mean(),q.e).power(f).max() for _ in range(400)];print("DRW tau",tau,"power",round(p0,3),"p(red noise)",np.mean(np.array(m)>=p0))
# WISE-era dust colour
j=json.load(open("unwise_epochs.json"));Z1,Z2=309.54,171.79;f1=Z1*10**(-.4*14.14);f2=Z2*10**(-.4*14.21);Bn=lambda l,T:1/(l**3*np.expm1(14387.77/l/T))
def boots(lo,hi):
    y=np.array(j["1"]["yr"]);k=(y>lo)&(y<hi);e1=np.array(j["1"]["f"])[k]-1;e2=np.array(j["2"]["f"])[k]-1;r=[];rng=np.random.default_rng(0)
    for _ in range(1000):
        i=rng.integers(0,k.sum(),k.sum());a_,b_=e1[i].mean()*f1,e2[i].mean()*f2
        try:r.append(brentq(lambda T:Bn(3.35,T)/Bn(4.6,T)-a_/b_,150,5000))
        except ValueError:pass
    return "%g-%g n=%d W1 excess %.3f+-%.3f W2 %.3f+-%.3f T=%.0f [%.0f,%.0f]"%(lo,hi,k.sum(),e1.mean(),e1.std()/k.sum()**.5,e2.mean(),e2.std()/k.sum()**.5,*np.percentile(r,[50,16,84]))
for w in((2016.2,2016.6),(2016.6,2020.1),(2020.1,2024.6),(2016.6,2024.6)):
    print(boots(*w)) if w[0]!=2016.2 else print("2016.43 W1,W2 rel",[(j[b]["f"][7]) for b in("1","2")])
o=json.load(open("spx_fit.json"));A=o["None"]["area"]*(1.495978707e13)**2;print("area cm2 %.2e, 1um 3 g/cc mass %.1e g, body diameter km %.0f"%(A,4/3*3*1e-4*A,2*(4/3*3*1e-4*A*3/(4*np.pi*3))**(1/3)/1e5))
for L in(.524,.69): r=(278.3/702)**2*L**.5;print("L*",L,"LIR/L*",o["None"]["L"][0]/L,"r_bb AU",r,"P d",365.25*(r**3/.85)**.5,"v km/s",29.78*(.85/r)**.5)
d=pd.read_csv("dl/EPOCH_PHOTOMETRY.bin");k=(2010+d.g_obs_time/365.25).between(2016.18,2016.19);print("first event, transits",list(zip(((d.g_obs_time[k]-d.g_obs_time[k].iloc[0])*24).round(1),d.g_mag[k].round(3),(1.0857/d.g_flux_over_error[k]).round(3))))
