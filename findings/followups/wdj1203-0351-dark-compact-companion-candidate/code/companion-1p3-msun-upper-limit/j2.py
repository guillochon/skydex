"""Joint posterior (emcee) and mass/period profiles. args: data-set tag, systematic floor (mas), list of surveys"""
from prof import *;import sys,pickle,time,json
def ground(use,sysm,G=None):
    G=pd.read_csv('ground_final.csv') if G is None else G;o={}
    for s in use:
        q=G[G.survey==s]
        if len(q):o[s]=(q.t.values,q.x.values,q.y.values,np.hypot(q.ex.values,sysm),np.hypot(q.ey.values,sysm))
    return o
if __name__=='__main__':
    tag,sysm,use=sys.argv[1],float(sys.argv[2]),sys.argv[3].split(',');free=[k for k in sys.argv[4].split(",") if k] if len(sys.argv)>4 else [];t0=time.time()
    F=Fit('gaia_epochs.csv',jit=.05,scale=1.471,ground=ground(use,sysm),free=free);S=[polish(F,t,[],200) for c,t in seeds(F,100000,10,seed=5)[:6]];S.sort(key=lambda z:z[0]);c0,t=S[0];dof=F.n-F.A.shape[1]-7
    print(tag,'chi2 %.1f/%d'%(c0,dof),'P %.2f M2 %.3f e %.3f i %.1f plx %.2f'%(10**t[0],10**t[6],t[1]**2+t[2]**2,np.degrees(np.arccos(t[4])),t[7]),flush=True)
    for s in F.g:
        d=F.g[s];x,y=F.predict(t,d[0]);print('   ',s,'%.1f/%d'%(((d[1]-x[0])**2/d[3]**2+(d[2]-y[0])**2/d[4]**2).sum(),2*len(d[0])))
    c,info=mcmc(F,S,n=int(sys.argv[5]) if len(sys.argv)>5 else 2500,seed=int(sys.argv[6]) if len(sys.argv)>6 else 4);np.save(f'post_{tag}.npy',c[::3]);q=lambda v:np.percentile(v,[.135,2.5,16,50,84,97.5,99.865]).round(3).tolist()
    r=dict(chi2=c0,dof=dof,best=t.tolist(),P=q(10**c[:,0]),M2=q(10**c[:,6]),e=q(c[:,1]**2+c[:,2]**2),inc=q(np.degrees(np.arccos(c[:,4]))),plx=q(c[:,7]),info=info)
    pr=profile(F,S,6,np.log10([.8,.9,1,1.1,1.2,1.3,1.38,1.5,1.7,2,2.3,2.7,3,4,5,8]).tolist());r['prof_M2']={round(10**k,2):round(v[0]-c0,2) for k,v in sorted(pr.items())}
    pr=profile(F,S,0,np.log10([9,10,11,12,13,14,15,16,18,20,23,27,35,60,150]).tolist());r['prof_P']={round(10**k,1):round(v[0]-c0,2) for k,v in sorted(pr.items())}
    json.dump(r,open(f'r_{tag}.json','w'),indent=1,default=float);print(json.dumps({k:v for k,v in r.items() if k!='best'},default=float),round(time.time()-t0))
