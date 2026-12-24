import numpy as np
from scipy.optimize import least_squares
r=np.load('wise_res.npy',allow_pickle=True).item();h,k,c,sig=6.626e-27,1.381e-16,2.998e10,5.67e-5
CAL={'1':3.60,'2':3.12}
r={q:(v[0],v[1],v[2]/CAL[q[0]],v[3]/CAL[q[0]],v[4],v[5],v[6]) for q,v in r.items()}
n=len([1 for q in r if q[0]=='1']);d1=[r[('1',e)] for e in range(n)];d2=[r[('2',e)] for e in range(n)]
W=np.array([3.3526,4.6028])*1e-4
def B(l,T):return 2*h*c**2/l**5/np.expm1(h*c/l/k/T)
def Bn(l,T):return B(l,T)*l*l/c
rng=np.random.default_rng(3)
z=.05;H=70
from astropy.cosmology import FlatLambdaCDM
D=FlatLambdaCDM(70,.3).luminosity_distance(z).cgs.value;print('D_L Mpc',D/3.0857e24)
kap=lambda l,a:{'carb':(l/1e-4)**-1.15*1e4,'sil':(l/1e-4)**-1.5*1.2e3}[a]  # cm2/g rough, 0.1um grains
bins={'2016.3':[4],'2016.8':[5],'2017.3-17.7':[6,7],'2018.3-18.7':[8,9],'2019.3-19.7':[10,11],'2020.3-20.7':[12,13],'2021.3-21.7':[14,15],'2022.3-22.7':[16,17],'2023.3-24.3':[18,19,20]}
E=0;prev=None;rows=[]
ref1=np.sqrt(1/sum(1/max(d1[e][3],7)**2 for e in range(4)));ref2=np.sqrt(1/sum(1/max(d2[e][3],13)**2 for e in range(4)));print('reference errors',ref1,ref2)
allT=[]
for nme,es in bins.items():
    def wm(d,fl):
        w=np.array([1/max(d[e][3],fl)**2 for e in es]);f=np.array([d[e][2] for e in es]);return (w*f).sum()/w.sum(),w.sum()**-.5
    f1,e1=wm(d1,8);f2,e2=wm(d2,14);e1=np.hypot(e1,ref1);e2=np.hypot(e2,ref2);day=np.mean([d1[e][0] for e in es])-57357
    # colour correction iterated: small for T 600-1200 K (few %) - ignored, 5% floor added
    s1=f1+rng.normal(size=4000)*np.hypot(e1,.04*f1);s2=f2+rng.normal(size=4000)*np.hypot(e2,.08*f2);ok=(s1>0)&(s2>0)
    Tg=np.arange(200,4000,5.);R=Bn(W[0]/(1+z),Tg)/Bn(W[1]/(1+z),Tg);T=np.interp((s1/s2)[ok],R,Tg)
    F=s2[ok]*1e-29;Rb=np.sqrt(F/(np.pi*Bn(W[1]/(1+z),T))/(1+z))*D;L=4*np.pi*Rb**2*sig*T**4
    q=lambda x:np.percentile(x,[16,50,84])
    # optically thin graphite
    Rt=R*(W[0]/W[1])**-1.15;Tt=np.interp((s1/s2)[ok],Rt,Tg);M=F*D**2/(1+z)/(kap(W[1]/(1+z),'carb')*Bn(W[1]/(1+z),Tt))/1.989e33
    print(f"{nme:12s} day {day:5.0f} W1 {f1:5.0f}+-{e1:3.0f} W2 {f2:5.0f}+-{e2:3.0f} | T {q(T).round(-1)} R {q(Rb/1e16).round(2)}e16cm L {q(L/1e41).round(1)}e41 | thin T {q(Tt).round(-1)} Mdust {np.array2string(q(M),precision=5)}")
    rows.append((nme,day,f1,e1,f2,e2,*q(T),*q(Rb),*q(L),*q(Tt),*q(M)))
rows=np.array(rows,dtype=object);t=rows[:,1].astype(float);L=rows[:,13].astype(float);k=slice(2,None)
print('E_IR 2017.3-2024 %.2e erg (blackbody)'%np.trapezoid(L[k],t[k]*86400/(1+z)))
np.save('dust.npy',rows,allow_pickle=True)

import csv
w=csv.writer(open('wise_lc.csv','w',newline=''));w.writerow(['band','mjd','n_frames','flux_uJy','err_uJy','control_ring_median_uJy','pre_explosion'])
for (b,e),v in r.items():w.writerow([b,round(v[0],1),v[1],round(v[2],1),round(max(v[3],{'1':7,'2':13}[b]),1),round(v[4]/CAL[b],1),v[0]<57400])
