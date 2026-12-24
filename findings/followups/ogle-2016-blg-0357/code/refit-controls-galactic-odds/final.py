import sys,json; sys.path.insert(0,'code')
from gal import *
OPT={'base':{},'no light term':dict(nolight=1),'NS kick 100':dict(kick=100),'NS kick 300':dict(kick=300),'NS x3':dict(fns=3),'A_I 1.8':dict(AI=1.8),'A_I 2.5':dict(AI=2.5),'bar x0.5':dict(bar=.5)}
tag,dl,seed=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); res={}
S=[load(tag+'_m',20000,seed),load(tag+'_p',20000,seed)]
V=lambda m:np.interp(m,[.1,.2,.3,.5,.6,.7,.8,.9,1,1.1,1.2,1.3,1.5,2],[18.,13.2,11.6,9.6,8.3,7.3,6.3,5.6,4.8,4.4,4.05,3.65,2.95,1.8])
BV=lambda m:np.interp(m,[.3,.5,.6,.7,.8,.9,1,1.1,1.2,1.3,1.5],[1.55,1.47,1.35,1.1,.9,.76,.65,.58,.53,.46,.35]); VK=lambda m:np.interp(m,[.1,.3,.5,.6,.7,.8,.9,1,1.1,1.2,1.3,1.5],[7,5,4,3.5,2.9,2.3,1.9,1.55,1.4,1.25,1.1,.85])
for lab,o in OPT.items():
    if tag!='two' and lab not in('base','no light term','NS kick 100'): continue
    R=[run(*s,o,keep=True,seed=seed+7) for s in S]; f=[1,np.exp(dl)]; tot=sum(f[i]*sum(v.sum() for v in R[i][0].values()) for i in (0,1)); J=lambda k:np.r_[R[0][1][k],R[1][1][k]]
    P={k:float(sum(f[i]*R[i][0][k].sum() for i in (0,1))/tot) for k in R[0][0]}; W={k:np.r_[R[0][0][k].sum(0),f[1]*R[1][0][k].sum(0)] for k in P}; wt=sum(W.values())
    r=dict(P=P,Pplus=float(f[1]*sum(v.sum() for v in R[1][0].values())/tot),M=wq(J('M'),wt,(2.5,16,50,84,97.5)).round(2).tolist(),DL=wq(J('DL'),wt).round(2).tolist(),neff=int(wt.sum()**2/(wt**2).sum())); res[lab]=r; print(tag,lab,{k:round(v,3) for k,v in P.items()},'P+ %.3f'%r['Pplus'],r['M'],r['DL'],r['neff'],flush=True)
    if lab=='base':
        for nm,w in [('all',wt),('flat',np.r_[np.ones(len(R[0][1]['M'])),f[1]*np.ones(len(R[1][1]['M']))])]+list(W.items())[:4]:
            im={}
            for y in (2027.5,2028.5,2030.5,2032.5):
                X=J('X'); th=J('th'); mu=J('mu'); ph=J('ph'); t=(y-2000)*365.25+2451545-T0-X[:,0]; n0,n1=np.cos(ph),np.sin(ph); u0=X[:,1]
                sN=mu*n0*t/365.25-th*u0*n1; sE=mu*n1*t/365.25+th*u0*n0; im[y]=dict(sep=wq(np.hypot(sN,sE),w).round(0).tolist(),pa=wq(np.degrees(np.arctan2(sE,sN))%360,w).round(0).tolist())
            res[lab]['im_'+nm]=im; print('  ',nm,im,'mu',wq(J('mu'),w).round(2),'M',wq(J('M'),w).round(2),'DL',wq(J('DL'),w).round(2))
        w=W['star']; M=J('M'); D=J('DL'); a=np.minimum(1,(1-np.exp(-D*abs(np.sin(b))/.125))/(1-np.exp(-8*abs(np.sin(b))/.125))); dm=5*np.log10(D*100)
        mV=V(M)+dm+3.86*a; mg={'V':mV,'B':mV+BV(M)+1.24*a,'I':Mi(M)+dm+2.15*a,'K':V(M)-VK(M)+dm+.36*a}; src=dict(V=18.38+.035,I=14.73,K=10.65); 
        res[lab]['mag']={k:wq(v,w).round(2).tolist() for k,v in mg.items()}; print('   lens star mags',res[lab]['mag'],'fluxfrac I',wq(10**(-.4*(mg['I']-14.707)),w).round(4))
json.dump(res,open(f'final_{tag}_{seed}.json','w'),indent=1)
