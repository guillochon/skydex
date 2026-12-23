import sys
import combined as comb;from combined import *;import sampler as fast,json,time
raw['w']+=.0533*raw['pf'];th=raw['th'];SY=np.column_stack([f(k*th) for k in(2,3,4) for f in(np.sin,np.cos)]+[np.nan_to_num(raw['cf'])]);ew=[.5]*6+[.3]
b=('ps1','ztf');nt=lambda m:combo(raw[m],b)
V=dict(all=lambda:combo(raw,b),gaia=lambda:gaia_data(raw),ztf=lambda:combo(raw,('ztf',)),ps1=lambda:combo(raw,('ps1',)),ground_x2=lambda:combo(raw,b,2.),scan_chroma=lambda:combo(raw,b,1.,extra=SY,ew=ew),no_last_half_year=lambda:nt(raw['t']<2019.6),no_first_year=lambda:nt(raw['t']>2015.95),odd=lambda:nt(np.arange(75)%2==1),even=lambda:nt(np.arange(75)%2==0),fov1=lambda:nt(raw['zeta']>-9) )
out={}
for v in sys.argv[1].split(','):
    ep=0.
    if v=='low_e_prior':D=V['all']();ep=2.
    elif v=='nojit':D=V['all']();
    else:D=V[v]()
    s,l,a=fast.run(D,seed=11,N=60,burn=9000,n=7000,thin=10,seeds=30000,epow=ep);show(v,s,l,a);m=np.exp(s[:,:,3]).ravel();out[v]=dict(M2=np.percentile(m,Q).round(3).tolist(),P=np.percentile(np.exp(s[:,:,0]),Q).round(3).tolist(),e=np.percentile(s[:,:,1],Q).round(3).tolist(),p_lt3=float((m<3).mean()),drift=float(rhat(s)))
    json.dump(out,open(f'var_{sys.argv[2]}.json','w'),indent=1)
