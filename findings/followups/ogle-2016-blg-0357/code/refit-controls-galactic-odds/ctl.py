"""Real unlensed neighbours: fit the event's own deflection pattern to their Gaia epochs. Also moved in time and direction, and with the lens signal injected."""
import sys,glob,os; sys.path.insert(0,'code')
from quiet import quiet; quiet()
from model import *
import load as LD
X0=np.array([5.,-.2534,4.036,-.017,.104,.034,.038]); C=pd.read_csv('ctl.csv').set_index('source_id'); rows=[];sh=[];cache='ctl_transits.csv'
have=pd.read_csv(cache) if os.path.exists(cache) else pd.DataFrame(columns=['sid']); T=[have] if len(have) else []
for f in glob.glob('ctl/*.csv'):
    sid=int(os.path.basename(f)[:-4])
    if sid in set(have.sid): continue
    a=pd.read_csv(f); o=[]
    for r in a.itertuples():
        t=LD.arr(r.obs_time_tcb)/86400e9; psi=np.radians(LD.arr(r.scan_pos_angle)); y=LD.arr(r.centroid_pos_al); e=LD.arr(r.centroid_pos_error_al); u=LD.arr(r.used_by_agis_al).astype(bool); ok=u&np.isfinite(y)&np.isfinite(e)&(e>0)
        if ok.sum()<3: continue
        W=1/e[ok]**2; o.append((sid,np.mean(t[ok])+float(r.obs_time_bary_corr)/86400e9+2455197.5,np.arctan2(np.sin(psi[ok]).mean(),np.cos(psi[ok]).mean()),r.parallax_factor_al,(W*y[ok]).sum()/W.sum(),W.sum()**-.5))
    o=pd.DataFrame(o,columns='sid jd psi plx w e'.split()); o['pe'],o['pn']=LD.obs(o.jd.values,.01); T.append(o)
D=pd.concat(T); D.to_csv(cache,index=False)
def kern(d,x,rot=0.):
    c,s=np.cos(rot),np.sin(rot); uN,uE=traj(d.jd.values-T0,d.pn.values,d.pe.values,x[0],x[1],np.exp(x[2]),x[3]*c-x[4]*s,x[3]*s+x[4]*c); a,u2=amag(uN,uE); g=x[6]; return (1-g)*a/((1-g)*a+g)*(uE*np.sin(d.psi.values)+uN*np.cos(d.psi.values))/(u2+2)
def fit(d,k,add=0):
    y=d.w.values+add; ty=(d.jd.values-2457936.875)/365.25; s,c=np.sin(d.psi.values),np.cos(d.psi.values); M=np.c_[s,c,d.plx.values,ty*s,ty*c,k]/d.e.values[:,None]; Y=y/d.e.values
    N=np.linalg.inv(M.T@M); b=N@(M.T@Y); r=((Y-M@b)**2).sum(); nu=len(Y)-7; q=max(r/nu,1); return b[5],(N[5,5]*q)**.5,r/nu,len(Y)
rng=np.random.default_rng(1)
for sid,d in D.groupby('sid'):
    d=d.sort_values('jd'); k=kern(d,X0)
    if len(d)<30: continue
    b=fit(d,k); i=fit(d,k,1.2*k); rows.append((sid,C.ruwe[sid],C.phot_g_mean_mag[sid],C.bp_rp[sid],*b,i[0],i[1]))
    for j in range(20):
        x=X0.copy(); x[0]+=rng.uniform(-500,900); q=fit(d,kern(d,x,rng.uniform(0,2*np.pi)))
        if q[1]<.4: sh.append((sid,C.ruwe[sid],q[0],q[1]))
R=pd.DataFrame(rows,columns='sid ruwe g c th s chi n ith is_'.split()); S=pd.DataFrame(sh,columns='sid ruwe th s'.split()); R.to_csv('ctl_null.csv',index=False); S.to_csv('ctl_shift.csv',index=False)
sg=lambda v:1.4826*np.median(abs(v-np.median(v)))
for lab,q,z in (('all',R,S),('ruwe<1.2',R[R.ruwe<1.2],S[S.ruwe<1.2]),('ruwe<1.2 & red',R[(R.ruwe<1.2)&(R.c>2.5)],S[S.sid.isin(R[(R.ruwe<1.2)&(R.c>2.5)].sid)])):
    t=q.th/q.s; print(lab,len(q),'median s %.3f'%q.s.median(),'thE mean %.3f sd %.3f mad %.3f'%(q.th.mean(),q.th.std(),sg(q.th)),'t sd %.2f'%t.std(),'|t|>3:',(abs(t)>3).sum(),'thE>1.17:',(q.th>1.17).sum(),'max |t| %.1f'%abs(t).max(),'chi2nu med %.2f'%q.chi.median(),'| injected 1.2:',np.percentile(q.ith,[16,50,84]).round(2))
    u=z.th/z.s; print('   shifted trials',len(z),'t sd %.2f'%u.std(),'t>3 %.4f t>4 %.4f t>5 %.4f'%tuple((u>k).mean() for k in (3,4,5)),'stars with t>4:',z[u>4].sid.nunique())
print(R.reindex((R.th/R.s).abs().sort_values(ascending=False).index).head(6).round(2).to_string())
