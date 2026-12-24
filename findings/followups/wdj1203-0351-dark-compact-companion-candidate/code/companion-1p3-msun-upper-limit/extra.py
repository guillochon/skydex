from orbit import *;from j2 import ground;from tie import mad;import json
G=pd.read_csv('ground_final.csv');A='PS1,VST2013,VIKING,KIDS,c4d'.split(',')
for free in([],['PS1']):
    F=Fit('gaia_epochs.csv',jit=.05,scale=1.471,ground=ground(A,8,G),free=free);t=np.array(json.load(open('r_ps1free.json' if free else 'r_all.json'))['best']);l=F.lin(t)[0];print('offset PS1' if free else 'fixed','lin',l.round(1),'+-',np.sqrt(np.diag(F.cov)).round(1)[4:])
    if free:raw=F.raw(t);continue
    x,y=F.predict(t,G.t.values);G['rx']=G.x-x[0];G['ry']=G.y-y[0];print(G[['img','t','rx','ry','ex','ey']].round(1).to_string())
    k=G.t>2026;W=1/np.hypot(G.ex,8)[k]**2;print('2026 mean resid',np.average(G.rx[k],weights=W),np.average(G.ry[k],weights=W))
    for s,q in G.groupby('survey'):
        ch=(q.rx**2/(q.ex**2+64)+q.ry**2/(q.ey**2+64)).sum();print(s,'chi2 %.1f/%d'%(ch,2*len(q)))
    print('gaia chi2',F.chi2(t)-((G.rx**2/(G.ex**2+64)+G.ry**2/(G.ey**2+64)).sum()))
# control stars: mean 2026 offset from the Gaia line; target from its own best straight line
C=pd.read_csv('ground_controls.csv');q=C[C.t>2026].groupby('star').agg(x=('x','mean'),y=('y','mean'),n=('x','size'));q=q[q.n>=4];print('controls 2026 mean n',len(q),'mad %.1f %.1f max %.1f %.1f'%(mad(q.x),mad(q.y),abs(q.x).max(),abs(q.y).max()))
q=C[(C.t<2013)].groupby('star').agg(x=('x','mean'),y=('y','mean'),n=('x','size'));print('controls 2010-12 mean n',len(q),'mad %.1f %.1f'%(mad(q.x),mad(q.y)))
# straight line test: Gaia + ground without companion
F=Fit('gaia_epochs.csv',jit=.05,scale=1.471,ground=ground(A,8,G));from scipy.optimize import minimize_scalar
th=np.array([1.,.1,.1,0,0,0,-9,11,.84]);print('no companion chi2',min(F.chi2(np.r_[th[:7],p,.84])[0] for p in np.arange(8,16,.1)),F.n)
c=np.load('post_all.npy');a=(10**(2*c[:,0])*(c[:,8]+10**c[:,6]))**(1/3);print('a_rel au',np.percentile(a,[16,50,84]),'mas',np.percentile(a*c[:,7],[16,50,84]));T=np.array([2027.2,2027.45,2028.2,2029.2,2030.2,2032.2]);x,y=orb(T,c);B=10**c[:,6]/(c[:,8]+10**c[:,6]);print('separation mas',[(t,np.percentile(np.hypot(x,y)[:,i]/B,[16,50,84]).round().tolist()) for i,t in enumerate(T)]);pa=np.degrees(np.arctan2(-x,-y));print('PA of companion',[np.percentile(np.mod(pa[:,i],360),[16,50,84]).round().tolist() for i in range(len(T))])
c=c[::max(1,len(c)//6000)];X,Y=F.predict(c,T);m=10**c[:,6]
for i,t in enumerate(T):print(t,'pos sd %.0f %.0f'%(X[:,i].std(),Y[:,i].std()),'corr M2 %.2f %.2f'%(np.corrcoef(X[:,i],m)[0,1],np.corrcoef(Y[:,i],m)[0,1]))
