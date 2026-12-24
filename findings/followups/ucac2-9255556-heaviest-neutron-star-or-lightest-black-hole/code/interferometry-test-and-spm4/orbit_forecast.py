"""Step 3. Predict old positions, test SPM4 against them, reweight the orbit, and predict where the companion is on the sky."""
import json,sys,numpy as np
Z='zen/code/';sys.path.insert(0,Z)
import orbit_model as om
inp=json.load(open(Z+'data/inputs.json'));old=inp['pos'];pm=np.array([-8.037269617969837,-2.016836724509403]) # DR4 gaia_source proper motion
model=lambda pos:om.Model(Z+'data/gaia_epochs_corr.npz',dict(inp,pos=pos),colour=Z+'data/colour_al.npz',colour_fixed=-.0025107)
def wq(v,w,p=(.025,.16,.5,.84,.975)):i=np.argsort(v);return np.interp(p,np.cumsum(w[i])/w.sum(),v[i])
s=json.load(open('spm4_tie.json'));pt=lambda t,o,e:dict(name='SPM4',t_ra=t,t_de=t,dra=(pm*(t-2017.5)+o)[0],dde=(pm*(t-2017.5)+o)[1],era=e[0],ede=e[1])
spm=[pt(1974.2,s['first'],s['e_first']),pt(2006.4,s['last'],s['e_last'])];M={'no old positions':model([]),"finding's four":model(old),'four + SPM4':model(old+spm)}
z=np.load(Z+'results/draws/ns_colesa_draws10k.npz');X=z['X'][:5000];lw=z['lnw_hostA'][:5000];LL={k:np.array([m.loglike(t) for t in X]) for k,m in M.items()};out={}
W=lambda k:np.exp((q:=lw+LL[k]-LL["finding's four"])-q.max())
for k in M:out[k]=dict(P=wq(np.exp(X[:,0]),W(k)).round(1).tolist(),M2=wq(X[:,6],W(k)).round(2).tolist());print(k,out[k])
m0=M['no old positions'];w0=W('no old positions');ts=np.array([1974.2,1998.37,2006.4])-2017.5;A=[]
for t in X:
    a,b,_=m0.predict(t,m0.T);y=m0.W-t[8]*m0.F-m0.sS*a-m0.cS*b;s2=np.exp(2*t[9]);l=np.linalg.solve(m0.N_al/s2+m0.Lam,m0.AW_al@y/s2);a,b,_=m0.predict(t,ts);A.append([l[0]+l[2]*ts+a,l[1]+l[3]*ts+b])
A=np.array(A)
for j,t in enumerate(ts+2017.5):out['pred_%.1f'%t]=[wq(A[:,c,j],w0).round(1).tolist() for c in(0,1)];print('predicted position (mas from DR4 2017.5)',t,out['pred_%.1f'%t])
print('SPM4 measured',[(round(p['dra']),round(p['era']),round(p['dde']),round(p['ede'])) for p in spm])
c2=[sum(((p[a]-np.average(A[:,c,j],weights=w0))/p[e])**2 for c,a,e in((0,'dra','era'),(1,'dde','ede'))) for p,j in zip(spm,(0,2))];out['spm_chi2']=sum(c2);print('chi2 of SPM4 against the prediction, 4 numbers: %.2f'%sum(c2))
def offset(tag,ys,n=4000):
    z=np.load(Z+f'results/draws/ns_{tag}_draws10k.npz');X=z['X'][:n];w=np.exp(z['lnw_hostA'][:n]-z['lnw_hostA'][:n].max());R=[]
    for t in X:a,b,_=m0.predict(t,np.asarray(ys)-2017.5);f=-(np.exp(t[7])+t[6])/t[6];R.append([a*f,b*f])
    return X,w,np.array(R)
for tag in('colesa','colour','main','norave_colesa','norave_colour'):
    ys=[2027.25,2028.25,2030.25];X,w,R=offset(tag,ys)
    for j,y in enumerate(ys):
        E,N=R[:,0,j],R[:,1,j];out[f'offset_{tag}_{y}']=dict(sep_mas=wq(np.hypot(E,N),w).round(1).tolist(),pa_deg=wq(np.degrees(np.arctan2(E,N))%360,w).round(0).tolist());print(tag,y,out[f'offset_{tag}_{y}'])
    if tag=='colesa':
        E,N=R[:,0,0],R[:,1,0];P=np.exp(X[:,0]);r=np.random.default_rng(1).choice(len(w),700,p=w/w.sum());np.savetxt('cloud.csv',np.c_[E,N,P,X[:,6]][r],'%.2f',',',header='E_mas,N_mas,P_yr,M2_Msun',comments='')
        for lo,hi in((10,25),(25,32),(32,40),(40,60),(60,100),(100,300)):k=(P>lo)&(P<hi);out[f'sep_P{lo}_{hi}']=wq(np.hypot(E,N)[k],w[k],(.16,.5,.84)).round(1).tolist();print('P',lo,hi,'sep',out[f'sep_P{lo}_{hi}'])
json.dump(out,open('orbit_forecast.json','w'),indent=1)
