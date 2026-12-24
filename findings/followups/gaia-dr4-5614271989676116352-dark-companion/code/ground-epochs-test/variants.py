import time;from combined import *
th=raw['th'];SY=np.column_stack([f(k*th) for k in(1,2,3,4) for f in(np.sin,np.cos)][2:]+[np.nan_to_num(raw['cf'])]);ew=[.5]*6+[.3];t=raw['t'];i=np.arange(len(t));N=lambda m:joint(raw[m],[new()])
V=dict(gaia=lambda:joint(raw,[]),new=lambda:joint(raw,[new()]),new_ztf=lambda:joint(raw,[new(),ztf()]),no2024=lambda:joint(raw,[new(('2024',))]),only2024=lambda:joint(raw,[new(('ps1','vphas','2017'))]),nops1=lambda:joint(raw,[new(('ps1',))]),x2=lambda:joint(raw,[new((),2.)]),off5=lambda:joint(raw,[new((),1.,5.)]),scan=lambda:joint(raw,[new()],SY,ew),nofirst6=lambda:N(t>2015.0),nofirstyr=lambda:N(t>2015.85),nolastyr=lambda:N(t<2019.05),odd=lambda:N(i%2==1),even=lambda:N(i%2==0),fov1=lambda:N(raw['zeta']>0),fov2=lambda:N(raw['zeta']<0),low_e=lambda:joint(raw,[new()]),err15=lambda:joint(raw,[new()]))
if __name__=='__main__':
    out={}
    for v in sys.argv[1].split(','):
        D=V[v]()
        if v=='err15':D.sig=np.where(D.isg,D.sig*1.5,D.sig)
        s,l,a=S.run(D,seed=int(sys.argv[3]) if len(sys.argv)>3 else 11,N=60,burn=9000,n=14000,thin=20,epow=2. if v=='low_e' else 0.);show(v,s,l,a);m=np.exp(s[:,:,3]).ravel();q=lambda x:np.percentile(x,Q).round(3).tolist()
        out[v]=dict(M2=q(m),P=q(np.exp(s[:,:,0])),e=q(s[:,:,1]),i=q(np.degrees(np.arccos(s[:,:,4]))),p_lt3=float((m<3).mean()),p_gt5=float((m>5).mean()),drift=float(rhat(s)));json.dump(out,open(f'var_{sys.argv[2]}.json','w'),indent=1)
        if v in('gaia','new','new_ztf'):np.savez(f'post_{v}.npz',s=s[::2],l=l[::2])
