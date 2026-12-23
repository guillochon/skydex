from variants import *
R={'II':3.3e-4,'IIn':3e-5,'Ib/c':1.3e-4,'Ia':6e-5,'Ia (super-C)':6e-7,'SLSN-I':1e-7,'TDE':5e-7}
d=pd.DataFrame(dict(cls=[GR[m['cls']] for m in M]));T={};P={}
for v in V:
    d['lnZ']=np.load(f'v_{v}.npy');b=bycls(d);T[v]=b-b['II'];x=b+np.log(pd.Series(R));p=np.exp(x-x.max());P[v]=p/p.sum()
T=pd.DataFrame(T).T[list(R)].round(1);print(T);print(pd.DataFrame(P).T[list(R)].round(4))
T.to_csv('class_evidence.csv')
F=dict(np.load('fd_0.npz'));out={}
for c in R:
    ks=d.index[d.cls==c];q=logsumexp([F[str(k)] for k in ks],axis=0)-np.log(len(ks));out[c]=q
O=pd.DataFrame(out,index=FD);print(O.sub(O.max()).round(1).T.to_string());O.to_csv('free_delay.csv')
w=pd.Series(R);allq=logsumexp(O.values+np.log(w[O.columns].values),axis=1);print(dict(zip(FD,np.round(allq-allq.max(),1))))
